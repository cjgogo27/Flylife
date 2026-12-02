from pathlib import Path
from urllib.request import urlopen, Request
import json
root=Path(__file__).resolve().parents[1]
rows=[]
for name in ["sirolimus","everolimus","temsirolimus","metformin","zotarolimus","DL001"]:
 url=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{name}/property/MolecularFormula,InChIKey,SMILES/JSON"
 try:
  body=urlopen(Request(url,headers={"User-Agent":"public pharmacology analysis"}),timeout=22).read()
  row=json.loads(body)["PropertyTable"]["Properties"][0]
  if not row.get("SMILES"): raise ValueError(str(row.keys()))
  (root/"inputs"/f"{name}_pubchem.json").write_bytes(body)
  print(name,row["CID"],row["MolecularFormula"],flush=True)
 except Exception as exc: print(name,str(exc),flush=True)
