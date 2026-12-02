from pathlib import Path
from urllib.request import urlopen
from urllib.error import HTTPError
import json,csv
root=Path(__file__).resolve().parents[1];out=root/"results"
rows=[]
initial=list(csv.DictReader((out/"chemical_structures.tsv").open(),delimiter="\t"))
round2=list(csv.DictReader((out/"refinement.tsv").open(),delimiter="\t"))[-1]
initial.append(dict(id=round2["candidate"],inchikey=round2["inchikey"],cid=""))
for r in initial:
 if r["cid"]: continue
 u=f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchikey/{r['inchikey']}/cids/JSON"
 try:
  record=json.load(urlopen(u,timeout=35)); ids=record["IdentifierList"]["CID"]; state="matched"
 except HTTPError as e:
  ids=[];state="no exact InChIKey match" if e.code==404 else f"API error {e.code}"
 except Exception as e:
  ids=[];state=type(e).__name__
 rows.append(dict(id=r["id"],key=r["inchikey"],result=state,cids=";".join(map(str,ids)),url=u))
with (out/"public_structure_lookup.tsv").open("w") as f:
 w=csv.DictWriter(f,fieldnames=rows[0].keys(),delimiter="\t");w.writeheader();w.writerows(rows)
print(rows)
