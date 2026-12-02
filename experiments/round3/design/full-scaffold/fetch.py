"""Download experimentally observed ligand instance coordinates plus deposited atom names."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib,json,requests
root=Path(__file__).resolve().parent
dest=root/"source"; dest.mkdir(exist_ok=True)
def download(pdb):
    url=f"https://models.rcsb.org/v1/{pdb.lower()}/ligand?auth_comp_id=RAP&encoding=sdf"
    purl=f"https://files.rcsb.org/download/{pdb}.pdb"
    rows=[]
    for name,u in [(f"{pdb}.sdf",url),(f"{pdb}.pdb",purl)]:
        resp=requests.get(u,timeout=50); resp.raise_for_status()
        content=resp.content
        if name.endswith(".sdf"): assert b"M  END" in content
        else: assert b"HETATM" in content
        (dest/name).write_bytes(content)
        rows.append(dict(file=name,url=u,sha256=hashlib.sha256(content).hexdigest()))
    return rows
with ThreadPoolExecutor(2) as ex: data=sum(ex.map(download,["1FKB","1FAP"]),[])
(dest/"sources.json").write_text(json.dumps(data,indent=2)+"\n")
for d in data:print(d)
