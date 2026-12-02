"""Materialize the seven published input tables using the recorded source SHA-256 values."""
import argparse
import hashlib
import json
import shutil
import tempfile
from pathlib import Path
from urllib.request import Request, urlopen

ROOT = Path(__file__).resolve().parent
PROVENANCE = ROOT / "study_tables" / "results" / "provenance.json"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch(source_dir, target_dir):
    manifest = json.loads(PROVENANCE.read_text(encoding="utf-8-sig"))["sources"]
    target_dir.mkdir(parents=True, exist_ok=True)
    for name, metadata in manifest.items():
        target = target_dir / name
        expected = metadata["sha256"]
        if target.exists():
            if sha256(target) != expected:
                raise ValueError(f"Unexpected existing file: {target}")
            print(f"Verified {name}")
            continue
        if source_dir is None:
            source = urlopen(Request(metadata["url"], headers={"User-Agent": "Flylife-reproduction/1.0"}), timeout=90)
        else:
            source = (source_dir / name).open("rb")
        with source, tempfile.NamedTemporaryFile(dir=target_dir, delete=False) as pending:
            staged = Path(pending.name)
            try:
                shutil.copyfileobj(source, pending)
            except BaseException:
                pending.close()
                staged.unlink(missing_ok=True)
                raise
        try:
            if sha256(staged) != expected:
                raise ValueError(f"SHA-256 mismatch for {name}")
            staged.replace(target)
        finally:
            staged.unlink(missing_ok=True)
        print(f"Verified {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--from-directory", type=Path, help="Use a local copy of the published files")
    parser.add_argument("--output", type=Path, default=ROOT / "study_tables" / "input")
    args = parser.parse_args()
    fetch(args.from_directory, args.output)

