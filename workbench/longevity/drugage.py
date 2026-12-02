"""Bounded, provenance-preserving import of the official DrugAge download.

This is an empirical literature catalog, not an efficacy predictor. A source row
is an observation, NOT an independent study. Negative results are selectively
curated by DrugAge; proportions must never be interpreted as success rates.
"""
from __future__ import annotations

import csv
import hashlib
import io
import json
import math
import os
import re
import tempfile
import urllib.parse
import urllib.request
import zipfile
from collections import Counter
from datetime import datetime, timezone
from pathlib import Path

SOURCE_URL = "https://genomics.senescence.info/drugs/dataset.zip"
LICENSE_URL = "https://genomics.senescence.info/legal.html"
SOURCE_PAGE = "https://genomics.senescence.info/drugs/"
DEFAULT_PATH = Path(__file__).resolve().parents[1] / "runtime" / "drugage.json"
MAX_DOWNLOAD = 8 * 1024 * 1024
MAX_CSV = 16 * 1024 * 1024
MAX_ROWS = 100_000
NOTICE = (
    "模型生物文献目录；原数据库对阴性结果选择性收录。记录数不是独立研究数，"
    "方向计数不是成功率，不预测人体延寿；未对异质研究的寿命百分比取平均。"
)
REQUIRED_COLUMNS = {
    "compound_name", "species", "gender", "pubmed_id",
    "avg_lifespan_change_percent", "avg_lifespan_significance",
    "max_lifespan_change_percent", "max_lifespan_significance",
}


class DrugAgeError(ValueError):
    """Download, schema or archive validation failed."""


def _number(value):
    if value is None:
        return None
    try:
        result = float(str(value).strip().removesuffix("%"))
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


def _text(value, limit=1000):
    return str(value or "").strip()[:limit]


def _direction(effect, significance):
    """Classify source-reported significance, never infer a p-value."""
    flag = _text(significance).upper()
    if flag in {"NS", "NO", "N", "NOT SIGNIFICANT", "NON-SIGNIFICANT"}:
        return "null"
    if effect is not None and flag in {"S", "YES", "Y", "SIGNIFICANT"}:
        if effect > 0:
            return "positive"
        if effect < 0:
            return "negative"
    return "unknown"


def normalize_archive(payload: bytes, fetched_at=None) -> dict:
    """Read a single expected CSV member in memory; never extract files."""
    if not isinstance(payload, bytes) or len(payload) > MAX_DOWNLOAD:
        raise DrugAgeError("DrugAge archive exceeds the download limit")
    try:
        archive = zipfile.ZipFile(io.BytesIO(payload))
    except (zipfile.BadZipFile, OSError) as exc:
        raise DrugAgeError("DrugAge response is not a ZIP archive") from exc
    with archive:
        infos = archive.infolist()
        if len(infos) > 20:
            raise DrugAgeError("Unexpected number of archive members")
        members = [x for x in infos if x.filename == "drugage.csv"]
        if len(members) != 1:
            raise DrugAgeError("Expected exactly one drugage.csv member")
        info = members[0]
        if info.file_size > MAX_CSV or info.flag_bits & 1:
            raise DrugAgeError("CSV is oversized or encrypted")
        try:
            with archive.open(info) as stream:
                csv_bytes = stream.read(MAX_CSV + 1)
            if len(csv_bytes) > MAX_CSV:
                raise DrugAgeError("CSV exceeds its decompression limit")
            csv_text = csv_bytes.decode("utf-8-sig")
        except (UnicodeError, zipfile.BadZipFile, RuntimeError) as exc:
            raise DrugAgeError("CSV could not be decoded or verified") from exc
    reader = csv.DictReader(io.StringIO(csv_text, newline=""))
    if not REQUIRED_COLUMNS.issubset(set(reader.fieldnames or [])):
        raise DrugAgeError("DrugAge schema changed; required columns are absent")
    records = []
    skipped = 0
    significance_values = Counter()
    for row_number, row in enumerate(reader, start=2):
        if row_number - 1 > MAX_ROWS:
            raise DrugAgeError("DrugAge exceeds the maximum row count")
        if None in row:
            raise DrugAgeError(f"Malformed CSV row {row_number}")
        name = _text(row.get("compound_name"))
        species = _text(row.get("species"))
        if not name or not species:
            skipped += 1
            continue
        avg = _number(row.get("avg_lifespan_change_percent"))
        maximum = _number(row.get("max_lifespan_change_percent"))
        avg_sig = _text(row.get("avg_lifespan_significance"))
        max_sig = _text(row.get("max_lifespan_significance"))
        significance_values[avg_sig or "missing"] += 1
        pmid = _text(row.get("pubmed_id"))
        pmid = pmid if re.fullmatch(r"[1-9][0-9]{0,11}", pmid) else None
        primary = "average" if avg is not None else "maximum" if maximum is not None else "missing"
        direction = _direction(avg, avg_sig) if primary == "average" else _direction(maximum, max_sig)
        # Hash all original fields to preserve distinct source observations even
        # when exposure details are omitted from this non-prescriptive catalog.
        row_digest = hashlib.sha256(json.dumps(row, sort_keys=True, ensure_ascii=False).encode()).hexdigest()
        records.append({
            "id": row_digest[:20], "source_row": row_number,
            "compound_name": name, "species": species,
            "strain": _text(row.get("strain")), "sex": _text(row.get("gender")),
            "itp": _text(row.get("ITP")).lower() == "yes",
            "pubmed_id": pmid,
            "source_url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/" if pmid else SOURCE_PAGE,
            "endpoint_used_for_count": primary, "direction": direction,
            "average": {"change_percent": avg, "significance": avg_sig,
                        "direction": _direction(avg, avg_sig)},
            "maximum": {"change_percent": maximum, "significance": max_sig,
                        "direction": _direction(maximum, max_sig)},
        })
    if not records:
        raise DrugAgeError("DrugAge contains no usable records")
    grouped = {}
    for row in records:
        # Exact normalized name grouping only: no unsupported synonym merging.
        key = " ".join(row["compound_name"].casefold().split())
        group = grouped.setdefault(key, {"name": row["compound_name"], "rows": []})
        group["rows"].append(row)
    compounds = []
    for key, group in grouped.items():
        rows = group["rows"]
        counts = Counter(x["direction"] for x in rows)
        pmids = sorted({x["pubmed_id"] for x in rows if x["pubmed_id"]})
        compounds.append({
            "id": hashlib.sha256(key.encode()).hexdigest()[:16], "name": group["name"],
            "species": sorted({x["species"] for x in rows}),
            "sex": sorted({x["sex"] for x in rows if x["sex"]}),
            "record_count": len(rows), "study_count": len(pmids),
            "unidentified_study_records": sum(x["pubmed_id"] is None for x in rows),
            "itp_records": sum(x["itp"] for x in rows),
            "positive_count": counts["positive"], "null_count": counts["null"],
            "negative_count": counts["negative"], "unknown_count": counts["unknown"],
            "pubmed_ids": pmids,
            "source_urls": [f"https://pubmed.ncbi.nlm.nih.gov/{x}/" for x in pmids],
        })
    compounds.sort(key=lambda x: (-x["study_count"], -x["record_count"], x["name"].casefold()))
    totals = Counter(x["direction"] for x in records)
    return {
        "schema_version": 1, "available": True, "notice": NOTICE,
        "provenance": {
            "source": "DrugAge / Human Ageing Genomic Resources",
            "url": SOURCE_URL, "source_page": SOURCE_PAGE,
            "fetched_at": fetched_at or datetime.now(timezone.utc).isoformat(),
            "sha256": hashlib.sha256(payload).hexdigest(),
            "csv_sha256": hashlib.sha256(csv_bytes).hexdigest(),
            "archive_bytes": len(payload), "csv_bytes": len(csv_bytes),
            "license": "CC BY 3.0", "license_url": LICENSE_URL,
            "attribution": "Human Ageing Genomic Resources (HAGR), João Pedro de Magalhães and contributors",
        },
        "summary": {
            "record_count": len(records), "compound_count": len(compounds),
            "study_count": len({x["pubmed_id"] for x in records if x["pubmed_id"]}),
            "species_count": len({x["species"] for x in records}),
            "skipped_rows": skipped, "direction_counts": dict(totals),
            "average_significance_values": dict(significance_values),
            "study_count_definition": "唯一 PMID 数；不代表独立实验数或独立实验室数。",
            "count_endpoint_rule": "有平均寿命数值时用其方向；否则使用最大寿命。未知显著性归 unknown，NS 归 null；各原始终点独立保留。",
        },
        "compounds": compounds, "records": records,
    }


def download_catalog(timeout=30) -> dict:
    """Download only the fixed official archive, with a strict size bound."""
    request = urllib.request.Request(SOURCE_URL, headers={"User-Agent": "LongevityRSI/0.1 (research catalog)"})
    with urllib.request.urlopen(request, timeout=timeout) as response:
        final = urllib.parse.urlparse(response.geturl())
        if final.scheme != "https" or final.hostname != "genomics.senescence.info":
            raise DrugAgeError("Unexpected download redirect")
        declared = response.headers.get("Content-Length")
        if declared and int(declared) > MAX_DOWNLOAD:
            raise DrugAgeError("DrugAge download is too large")
        payload = response.read(MAX_DOWNLOAD + 1)
    return normalize_archive(payload)


def save_catalog(catalog: dict, path=None) -> Path:
    """Atomic replace preserves the previous snapshot on failed download/parse."""
    destination = Path(path) if path is not None else DEFAULT_PATH
    destination.parent.mkdir(parents=True, exist_ok=True)
    data = json.dumps(catalog, ensure_ascii=False, indent=2, allow_nan=False)
    name = None
    try:
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=destination.parent, suffix=".tmp", delete=False) as f:
            name = f.name
            f.write(data + "\n")
            f.flush()
            os.fsync(f.fileno())
        os.replace(name, destination)
    finally:
        if name and os.path.exists(name):
            os.unlink(name)
    return destination


def load_catalog(path=None) -> dict:
    source = Path(path) if path is not None else DEFAULT_PATH
    if not source.exists():
        return {"available": False, "notice": NOTICE, "provenance": None, "summary": {}, "compounds": [], "records": []}
    if source.stat().st_size > 64 * 1024 * 1024:
        raise DrugAgeError("Local catalog is oversized")
    result = json.loads(source.read_text(encoding="utf-8"))
    if result.get("schema_version") != 1 or not isinstance(result.get("compounds"), list):
        raise DrugAgeError("Invalid local catalog schema")
    return result


def query_catalog(q="", limit=100, path=None) -> dict:
    catalog = load_catalog(path)
    query = str(q).strip().casefold()[:200]
    bounded_limit = max(1, min(int(limit), 500))
    selected = [c for c in catalog["compounds"] if not query or query in " ".join([c["name"], *c["species"], *c["pubmed_ids"]]).casefold()]
    return {
        "available": catalog["available"], "notice": catalog["notice"],
        "provenance": catalog["provenance"], "summary": catalog["summary"],
        "query": query, "total_matches": len(selected),
        "compounds": selected[:bounded_limit], "limit": bounded_limit,
    }
