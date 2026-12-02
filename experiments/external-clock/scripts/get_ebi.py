"""Download the deposited count matrices and sample metadata for E-MTAB-16089."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.request import urlopen
import hashlib, shutil
out=Path(__file__).resolve().parents[1]/"inputs";out.mkdir(exist_ok=True)
root="https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/089/E-MTAB-16089/Files/"
names=["Rawcounts_InVitroaging_Treatments.csv","Rawcounts_InVitroaging_Treatments1.txt",
       "Rawcounts_InVitroaging_Controls.csv","E-MTAB-16089.idf.txt","E-MTAB-16089.sdrf.txt"]
def get(name):
 # The archive puts metadata in the same folder as the count matrices.
 with urlopen(root+name,timeout=120) as remote, NamedTemporaryFile(dir=out,delete=False) as tmp:
  shutil.copyfileobj(remote,tmp)
 dest=out/name; path=Path(tmp.name)
 if path.stat().st_size<1000:
  path.unlink();raise ValueError(f"Truncated source {name}")
 path.replace(dest)
 return f"{hashlib.sha256(dest.read_bytes()).hexdigest()}  {name}"
if __name__=="__main__":
 with ThreadPoolExecutor(max_workers=4) as pool:
  print("\n".join(pool.map(get,names)))
