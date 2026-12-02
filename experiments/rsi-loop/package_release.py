"""Create a redistributable source and result archive without copying a live database."""
import argparse
from hashlib import sha256
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

ROOT=Path(__file__).resolve().parent
SECTIONS={"data","external","geometry_reference","geometry","runs"}
LIVE_EXPORTS={"work_orders.csv","status.json","rounds.csv"}


def included(path):
    rel=path.relative_to(ROOT)
    if any(part in {"__pycache__",".git","service"} for part in rel.parts):
        return False
    if path.suffix in {".pyc",".tmp",".log"} or path.name.endswith(("-shm","-wal","-journal")):
        return False
    if len(rel.parts)==1:
        return path.suffix in {".md",".py",".json",".txt"}
    if rel.parts[0]=="live":
        return len(rel.parts)==2 and rel.name in LIVE_EXPORTS
    return rel.parts[0] in SECTIONS


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("destination",type=Path)
    args=parser.parse_args()
    with ZipFile(args.destination,"w",compression=ZIP_DEFLATED,compresslevel=6) as archive:
        for p in sorted(ROOT.rglob("*")):
            if p.is_file() and included(p):
                archive.write(p,p.relative_to(ROOT))
    with ZipFile(args.destination) as archive:
        if archive.testzip() is not None:
            raise RuntimeError("Archive CRC verification failed")
        print(len(archive.infolist()),"files",args.destination.stat().st_size,"bytes")
    print("SHA256",sha256(args.destination.read_bytes()).hexdigest())


if __name__=="__main__":
    main()

