"""Linux runner for the pinned Clock analysis. See README.md and --help."""
import argparse
import hashlib
import io
import json
import os
from pathlib import Path
import socket
import subprocess
import sys
import time
import uuid
import zipfile

COMMIT = "1c42fb6841e13b81efbdef76e0d1c082c75d9405"
MD5 = "95452c3ad6153afdd8e71c3afb76468e"
HERE = Path(__file__).resolve().parent
STAGES = {
    "ProcessFibroblastData.R": ["AllSamples_raw.rds", "AllSamples_meta.rds", "TrainingData_raw.rds", "TrainingData_meta.rds"],
    "SelectProcesses.R": ["selected_processes.txt"],
    "TrainClock.R": ["model_path.txt", "SVAModel.RData", "TrainTestSamples.RData", "fixed_processes.txt", "GenesForTPMNorm.rds"],
    "ApplyNewData.R": ["Applied.rds", "applied.tsv", "validation_predictions.tsv"],
}


def replace(text, source, dest):
    if text.count(source) != 1:
        raise ValueError("Pinned source did not contain one occurrence of " + source)
    return text.replace(source, dest)


def prepare(repo, data, work):
    archive = subprocess.check_output(["git", "-C", str(repo), "archive", "--format=zip", COMMIT])
    with zipfile.ZipFile(io.BytesIO(archive)) as src:
        src.extractall(work)
    h = hashlib.md5()
    with data.open("rb") as f:
        for block in iter(lambda: f.read(2**20), b""):
            h.update(block)
    if h.hexdigest() != MD5:
        raise ValueError("Data checksum differs from the authors' Zenodo archive")
    with zipfile.ZipFile(data) as src:
        for item in src.infolist():
            if item.filename.split("/")[0] in ("Data", "ProcessSelectionData"):
                src.extract(item, work)
    prepare_scripts(work)


def prepare_scripts(work):
    """Keep author sources untouched and make the four batch-mode copies."""
    for filename in STAGES:
        raw = (work / filename).read_text(encoding="utf-8")
        if "h2o.init(" in raw:
            raw = replace(raw, "h2o.init(", 'h2o.init(name=Sys.getenv("CLOCK_CLUSTER"), ip="127.0.0.1", ')
            if filename == "SelectProcesses.R":
                raw = replace(raw, 'port = 43295', 'port = as.integer(Sys.getenv("CLOCK_PORT"))')
            else:
                raw = replace(raw, 'nthreads = 4)', 'nthreads = 4, port=as.integer(Sys.getenv("CLOCK_PORT")))')
        if filename == "SelectProcesses.R":
            raw += '\nwriteLines(priorProcs, "selected_processes.txt")\nh2o.shutdown(prompt=FALSE)\n'
        if filename == "TrainClock.R":
            raw = replace(raw, 'h2o.saveModel(model, path = "./")',
                          'writeLines(h2o.saveModel(model, path="./"), "model_path.txt")\n'
                          'writeLines(priorProcs, "fixed_processes.txt")')
        if filename == "ApplyNewData.R":
            raw = replace(raw, '"./GLM_model_R_1792823899860_1"', 'readLines("model_path.txt", n=1)')
            raw = replace(raw, 'View(meta_comb_apply_wPreds)', '# Use the noninteractive TSV export below.')
            raw += "\n" + (HERE / "export.R").read_text(encoding="utf-8")
        (work / ("run_" + filename)).write_text(raw, encoding="utf-8")


def free_port():
    while True:
        with socket.socket() as front, socket.socket() as back:
            front.bind(("127.0.0.1", 0))
            port = front.getsockname()[1]
            if port >= 65534:
                continue
            try:
                back.bind(("127.0.0.1", port + 1))
            except OSError:
                continue
            return port


def run_stage(work, name, script, env):
    print(name, flush=True)
    with (work / (name + ".log")).open("a", encoding="utf-8") as log:
        print("\nAttempt at", time.strftime("%Y-%m-%dT%H:%M:%S%z"), file=log, flush=True)
        subprocess.run(["Rscript", "--vanilla", script], cwd=work, env=env,
                       stdout=log, stderr=subprocess.STDOUT, check=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True, help="an existing Git checkout containing the pinned commit")
    parser.add_argument("--zip", type=Path, required=True, help="the authors' Zenodo ZIP")
    parser.add_argument("--run", type=Path, required=True, help="a new or previously prepared private run directory")
    parser.add_argument("--allow-version-differences", action="store_true", help="record and allow alternate package versions")
    parser.add_argument("--prepare-only", action="store_true")
    args = parser.parse_args()
    work = args.run.resolve()
    profile = {"source": COMMIT, "data_md5": MD5, "allow_version_differences": args.allow_version_differences}
    profile["tools"] = {name: hashlib.sha256((HERE / name).read_bytes()).hexdigest()
                        for name in ("reproduce.py", "environment.R", "export.R")}
    if not work.exists():
        work.mkdir(parents=True)
        prepare(args.repo.resolve(), args.zip.resolve(), work)
        (work / "manifest.json").write_text(json.dumps(profile, indent=2), encoding="utf-8")
    elif not (work / "manifest.json").is_file() or json.loads((work / "manifest.json").read_text()) != profile:
        raise ValueError("Choose a new run directory; the current one has no matching run manifest")
    if args.prepare_only:
        return
    lock = work / ".running"
    lock.mkdir()
    try:
        env = os.environ.copy()
        env["ALLOW_CLOCK_VERSION_DIFFERENCES"] = "1" if args.allow_version_differences else "0"
        run_stage(work, "environment", str(HERE / "environment.R"), env)
        upstream_reran = False
        for script, outputs in STAGES.items():
            stage = Path(script).stem
            marker = work / (stage + ".done")
            if not upstream_reran and marker.is_file() and all((work / x).is_file() for x in outputs):
                continue
            upstream_reran = True
            # An interrupted rerun must not leave dependent stages marked as current.
            for dependent in list(STAGES)[list(STAGES).index(script):]:
                (work / (Path(dependent).stem + ".done")).unlink(missing_ok=True)
            env["CLOCK_CLUSTER"] = "clock_" + uuid.uuid4().hex
            env["CLOCK_PORT"] = str(free_port())
            run_stage(work, stage, "run_" + script, env)
            if not all((work / x).is_file() for x in outputs):
                raise ValueError("Missing stage output from " + stage)
            marker.touch()
        subprocess.run([sys.executable, str(HERE / "verify.py"), str(work)], check=True)
    finally:
        lock.rmdir()


if __name__ == "__main__":
    main()

