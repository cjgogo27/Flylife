"""Durable queue for matched measurements; no assay results are imputed."""

import argparse
import csv
import hashlib
import io
import json
import math
import os
import sqlite3
import tempfile
from contextlib import contextmanager
from pathlib import Path
from urllib.parse import urlsplit

CTX = ("cohort", "endpoint", "unit", "control", "condition")
REQUEST = ("request_id", "id", *CTX)
FORM = (
    *REQUEST,
    "measurement_id",
    "donor_id",
    "replicate_id",
    "candidate_value",
    "control_value",
    "source_ref",
    "source_locator",
    "qc_status",
)
EVIDENCE = (*FORM, "local_artifact_sha256")
CANDIDATE = ("id", "smiles", "inchikey")
DDL = """
CREATE TABLE IF NOT EXISTS compound(id TEXT PRIMARY KEY, smiles TEXT NOT NULL, inchikey TEXT NOT NULL UNIQUE);
CREATE TABLE IF NOT EXISTS orders(request_id TEXT PRIMARY KEY, id TEXT NOT NULL REFERENCES compound(id),
 cohort TEXT NOT NULL,endpoint TEXT NOT NULL,unit TEXT NOT NULL,control TEXT NOT NULL,condition TEXT NOT NULL,
 UNIQUE(id,cohort,endpoint,unit,control,condition));
CREATE TABLE IF NOT EXISTS obs(measurement_id TEXT PRIMARY KEY,request_id TEXT NOT NULL REFERENCES orders(request_id),
 donor_id TEXT NOT NULL,replicate_id TEXT NOT NULL,candidate_value REAL NOT NULL,control_value REAL NOT NULL,
 source_ref TEXT NOT NULL,source_locator TEXT NOT NULL,qc_status TEXT NOT NULL,local_artifact_sha256 TEXT NOT NULL,
 UNIQUE(request_id,donor_id,replicate_id), UNIQUE(request_id,source_ref,source_locator));
"""


def connect(path, create=False):
    path = Path(path)
    if create:
        path.parent.mkdir(parents=True, exist_ok=True)
    con = sqlite3.connect(
        path.resolve().as_uri() + ("?mode=rwc" if create else "?mode=rw"),
        uri=True,
        isolation_level=None,
        timeout=30,
    )
    con.row_factory = sqlite3.Row
    con.execute("PRAGMA foreign_keys=ON")
    if create:
        con.executescript(DDL)
    return con


@contextmanager
def atomic(con):
    con.execute("BEGIN IMMEDIATE")
    try:
        yield
        con.commit()
    except BaseException:
        con.rollback()
        raise


def read_csv(path, required):
    with Path(path).open(encoding="utf-8-sig", newline="") as f:
        reader = csv.DictReader(f)
        fields = reader.fieldnames or []
        if len(set(fields)) != len(fields) or any(k not in fields for k in required):
            raise ValueError(
                "Incorrect or duplicate CSV columns; need " + ",".join(required)
            )
        result = []
        for line, row in enumerate(reader, 2):
            if None in row or any(not (row[k] or "").strip() for k in required):
                raise ValueError(f"{path} line {line}: missing field or excess columns")
            result.append({k: (row[k] or "").strip() for k in fields})
    if not result:
        raise ValueError(f"Empty CSV: {path}")
    return result


def save_csv(path, fields, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(
        mode="w", encoding="utf-8", newline="", dir=path.parent, delete=False
    ) as f:
        name = f.name
        try:
            writer = csv.DictWriter(f, fieldnames=fields, extrasaction="ignore")
            writer.writeheader()
            writer.writerows(rows)
            f.flush()
            os.fsync(f.fileno())
        except BaseException:
            f.close()
            Path(name).unlink(missing_ok=True)
            raise
    try:
        os.replace(name, path)
    finally:
        Path(name).unlink(missing_ok=True)


def register(con, items):
    for row in items:
        vals = tuple(row[k] for k in CANDIDATE)
        old = con.execute(
            "SELECT id,smiles,inchikey FROM compound WHERE id=?", (vals[0],)
        ).fetchone()
        if old:
            if tuple(old) != vals:
                raise ValueError("Conflicting compound " + vals[0])
        else:
            con.execute("INSERT INTO compound VALUES(?,?,?)", vals)


def request(con, cid, ctx):
    vals = (cid, *(ctx[k] for k in CTX))
    if not all(isinstance(x, str) and x.strip() == x and x for x in vals):
        raise ValueError("Blank or padded request field")
    rid = hashlib.sha256(
        json.dumps(vals, ensure_ascii=False, separators=(",", ":")).encode()
    ).hexdigest()
    con.execute(
        "INSERT INTO orders VALUES(?,?,?,?,?,?,?) ON CONFLICT(request_id) DO NOTHING",
        (rid, *vals),
    )
    return rid


def form_rows(con):
    q = """SELECT orders.*, compound.smiles, compound.inchikey, count(obs.measurement_id) AS n_measurements,
         count(distinct obs.donor_id) AS n_units FROM orders JOIN compound USING(id)
         LEFT JOIN obs USING(request_id) GROUP BY request_id ORDER BY id,request_id"""
    return [dict(row) for row in con.execute(q)]


def source_digest(row, root):
    ref = row["source_ref"]
    if ref.startswith("https://") and urlsplit(ref).hostname:
        return ""
    if ref.startswith("doi:10.") and "/" in ref:
        return ""
    if not root:
        raise ValueError(
            "source_ref must be HTTPS/DOI or a file relative to --source-root"
        )
    root = Path(root).resolve()
    p = (root / ref).resolve()
    if not p.is_relative_to(root) or not p.is_file():
        raise ValueError("Unresolvable source artifact " + ref)
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda: f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def import_rows(con, rows, source_root=None):
    contexts = {tuple(r[k] for k in CTX) for r in rows}
    if len(contexts) != 1:
        raise ValueError(
            "One assay context per file; split distinct endpoints or conditions"
        )
    created = 0
    for row in rows:
        if row["qc_status"] != "pass":
            raise ValueError("Only QC-passed observations are eligible; see LIVE.md")
        rid = row["request_id"]
        order = con.execute(
            "SELECT * FROM orders WHERE request_id=?", (rid,)
        ).fetchone()
        if not order or any(row[k] != order[k] for k in REQUEST):
            raise ValueError("Unrequested or mismatched measurement " + rid)
        cand, ctrl = map(float, (row["candidate_value"], row["control_value"]))
        if not all(map(math.isfinite, (cand, ctrl, cand - ctrl))):
            raise ValueError("Nonfinite paired observation")
        vals = (
            row["measurement_id"],
            rid,
            row["donor_id"],
            row["replicate_id"],
            cand,
            ctrl,
            row["source_ref"],
            row["source_locator"],
            row["qc_status"],
            source_digest(row, source_root),
        )
        old = con.execute(
            "SELECT * FROM obs WHERE measurement_id=?", (vals[0],)
        ).fetchone()
        if old:
            if tuple(old) != vals:
                raise ValueError("Conflicting replay of measurement " + vals[0])
        else:
            con.execute("INSERT INTO obs VALUES(?,?,?,?,?,?,?,?,?,?)", vals)
            created += 1
    return created


def donor_values(con, ctx):
    where = " AND ".join("orders." + k + "=?" for k in CTX)
    sql = f"""SELECT orders.id, obs.donor_id, avg(obs.candidate_value-obs.control_value) AS paired_difference
            FROM orders JOIN obs USING(request_id) WHERE {where}
            GROUP BY orders.id, obs.donor_id ORDER BY orders.id, obs.donor_id"""
    result = {}
    for row in con.execute(sql, tuple(ctx[k] for k in CTX)):
        result.setdefault(row["id"], {})[row["donor_id"]] = row["paired_difference"]
    return result


def comparable_labels(db_path, cohort, endpoint, unit, control, condition):
    ctx = dict(zip(CTX, (cohort, endpoint, unit, control, condition)))
    con = connect(db_path)
    try:
        return [
            dict(
                id=cid,
                mean_difference=math.fsum(v.values()) / len(v),
                n_independent_units=len(v),
                unit=unit,
            )
            for cid, v in donor_values(con, ctx).items()
        ]
    finally:
        con.close()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--db", required=True)
    sub = p.add_subparsers(dest="cmd", required=True)
    init = sub.add_parser("init")
    init.add_argument("--candidates", required=True)
    req = sub.add_parser("request")
    ids = req.add_mutually_exclusive_group(required=True)
    ids.add_argument("--ids", nargs="+")
    ids.add_argument("--all", action="store_true")
    export = sub.add_parser("export-requests")
    export.add_argument("--out", required=True)
    imp = sub.add_parser("ingest")
    imp.add_argument("--csv", required=True)
    imp.add_argument("--source-root")
    ev = sub.add_parser("evidence")
    ev.add_argument("--out", required=True)
    labels = sub.add_parser("labels")
    labels.add_argument("--out", required=True)
    for parser in (req, labels):
        for k in CTX:
            parser.add_argument("--" + k, required=True)
    a = p.parse_args()
    con = connect(a.db, create=a.cmd == "init")
    try:
        if a.cmd == "init":
            with atomic(con):
                register(con, read_csv(a.candidates, CANDIDATE))
        elif a.cmd == "request":
            ctx = {k: getattr(a, k) for k in CTX}
            with atomic(con):
                cids = (
                    [r[0] for r in con.execute("SELECT id FROM compound ORDER BY id")]
                    if a.all
                    else a.ids
                )
                for cid in cids:
                    print(request(con, cid, ctx))
        elif a.cmd == "ingest":
            with atomic(con):
                count = import_rows(con, read_csv(a.csv, FORM), a.source_root)
            print(f"Accepted new measurements: {count}")
        elif a.cmd == "export-requests":
            save_csv(
                a.out,
                (*FORM, "smiles", "inchikey", "n_measurements", "n_units"),
                form_rows(con),
            )
        elif a.cmd == "evidence":
            sql = "SELECT orders.*,obs.* FROM orders JOIN obs USING(request_id) ORDER BY id,donor_id,replicate_id"
            save_csv(a.out, EVIDENCE, [dict(r) for r in con.execute(sql)])
        elif a.cmd == "labels":
            rows = comparable_labels(a.db, *(getattr(a, k) for k in CTX))
            save_csv(
                a.out, ("id", "mean_difference", "n_independent_units", "unit"), rows
            )
    finally:
        con.close()


if __name__ == "__main__":
    try:
        main()
    except (OSError, ValueError, sqlite3.Error) as e:
        raise SystemExit(str(e))
