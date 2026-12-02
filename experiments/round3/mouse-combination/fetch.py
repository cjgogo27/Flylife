"""Retrieve the C2017 workbook from the Jackson Laboratory's ITP1 project."""
from pathlib import Path
from urllib.request import Request, urlopen
import hashlib

url = "https://phenome.jax.org/getcurationfile?id=737&mode=download"
sha = "1f1ab41e6497c92bc926ee9ba63f617a239549745ecd2ceede7932fdbf36dc1f"

def main():
    dest = Path(__file__).resolve().parent / "ITP_C2017_Lifespan.xlsx"
    if dest.exists() and hashlib.sha256(dest.read_bytes()).hexdigest()==sha:
        print("Verified existing input",dest.name)
        return
    with urlopen(Request(url,headers={"User-Agent":"Mozilla/5.0","Referer":"https://phenome.jax.org/projects/ITP1"}),timeout=60) as response:
        data = response.read()
    if hashlib.sha256(data).hexdigest()!=sha:
        raise ValueError("Public workbook changed; validate the new source before analysis")
    dest.write_bytes(data)
    print("Verified downloaded input",dest.name)


if __name__=="__main__":
    main()
