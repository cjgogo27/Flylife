"""Fetch frozen input data, verify gene-count files and retain GEO group labels."""
import csv
import gzip
import hashlib
import io
import json
import re
import sys
import time
from pathlib import Path
from urllib.request import Request, urlopen
from zipfile import ZipFile

root = Path(__file__).resolve().parents[1]
inputs = root / "inputs"
inputs.mkdir(parents=True, exist_ok=True)

def fetch(url, timeout=90):
    req = Request(url, headers={"User-Agent": "GSE297984-Clock-reanalysis/1.0"})
    with urlopen(req, timeout=timeout) as source:
        return source.read()

series = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297984/matrix/GSE297984_series_matrix.txt.gz"
dee = "https://dee2.io/huge/hsapiens/SRP587395_GSE297984.zip"
gsm_ids = ["GSM" + str(i) for i in range(9003669, 9003693)]
api = "https://maayanlab.cloud/sigpy/data/samples"
query = api + "?gsm_ids=" + ",".join(gsm_ids) + "&species=human"

for name, url in [("GSE297984_series_matrix.txt.gz", series), ("archive_dee2.zip", dee)]:
    if not (inputs / name).exists():
        (inputs / name).write_bytes(fetch(url))

arch_file = inputs / "archive_archs4.zip"
if not arch_file.exists():
    key = json.loads(fetch(query))["task_id"]
    for _ in range(45):
        status = json.loads(fetch(f"{api}/status/{key}"))
        print("ARCHS4", status, flush=True)
        if status["status"] in {"SUCCESS", "COMPLETED", "COMPLETE"}:
            break
        if status["status"] == "FAILURE":
            raise RuntimeError(status)
        time.sleep(2)
    archive = fetch(f"{api}/download/{key}")
    with ZipFile(io.BytesIO(archive)) as z:
        assert z.namelist() == ["matrix.tsv"]
    arch_file.write_bytes(archive)
manifest = []
for name, url in [("GSE297984_series_matrix.txt.gz", series), ("archive_archs4.zip", query), ("archive_dee2.zip", dee)]:
    raw = (inputs / name).read_bytes()
    manifest.append((name, hashlib.sha256(raw).hexdigest(), url))
with (inputs / "sources.tsv").open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["file", "sha256", "source"])
    w.writerows(manifest)

with gzip.open(inputs / "GSE297984_series_matrix.txt.gz", "rt") as f:
    lines = list(csv.reader(f, delimiter="\t"))
titles = next(line[1:] for line in lines if line and line[0] == "!Sample_title")
ids = next(line[1:] for line in lines if line and line[0] == "!Sample_geo_accession")
assert ids == gsm_ids and len(titles) == len(ids)
with (inputs / "sample_sheet.tsv").open("w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["sample", "title", "day", "age", "treatment"])
    for gsm, title in zip(ids, titles):
        day, age, treatment = re.fullmatch(r"RNA_LS_\d+_D(\d+)_(\d+)y_(DMSO|2c|7c)", title).groups()
        w.writerow([gsm, title, day, age, treatment])

with ZipFile(arch_file) as z:
    raw = z.read("matrix.tsv")
    assert raw.split(b"\n",1)[0].strip().decode().split("\t") == gsm_ids
    (inputs / "archs4.tsv").write_bytes(raw)
with ZipFile(inputs / "archive_dee2.zip") as z:
    prefix = "SRP587395_GSE297984/"
    meta = list(csv.DictReader(io.StringIO(z.read(prefix+"MetadataSummary.tsv").decode()), delimiter="\t"))
    mapping = {x["SRR_accession"]: re.search(r"GSM[0-9]+",x["Experiment_title"]).group(0) for x in meta}
    raw = z.read(prefix + "GeneCountMatrix.tsv")
    header, rest = raw.split(b"\n", 1)
    cols = header.decode().strip().split("\t")
    assert all(x in mapping for x in cols[1:])
    (inputs / "dee2.tsv").write_bytes(("\t".join([cols[0],*(mapping[x] for x in cols[1:])]) + "\n").encode() + rest)
    (inputs / "dee2_qc.tsv").write_bytes(z.read(prefix+"MetadataSummary.tsv"))

print("All inputs ready",[(i[0],i[1]) for i in manifest], flush=True)
