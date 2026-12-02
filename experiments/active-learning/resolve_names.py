"""Resolve published intervention names to PubChem stereochemical SMILES without using assay labels."""
from pathlib import Path
import concurrent.futures
import json
import threading
import time
from urllib.parse import quote

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / "pubchem"
CACHE.mkdir(exist_ok=True)
LOCK = threading.Lock()
LAST = 0.0

def resolve(item):
    index, name = item
    destination = CACHE/f"{index:03d}.json"
    if destination.exists():
        old=json.loads(destination.read_text(encoding="utf8"))
        if old["name"]==name and old["status"] in ["ok","not_found"]:
            return old
    endpoint="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"+quote(name,safe="")+"/property/SMILES,InChIKey,MolecularFormula/JSON"
    out={"name":name,"source":endpoint,"status":"unavailable"}
    for attempt in range(4):
        global LAST
        with LOCK:
            time.sleep(max(0,0.31-(time.monotonic()-LAST)))
            LAST=time.monotonic()
        try:
            response=requests.get(endpoint,timeout=20)
            if response.status_code==404:
                out["status"]="not_found";break
            if response.status_code in [429,500,502,503,504]: time.sleep(3*(1+attempt));continue
            response.raise_for_status()
            props=response.json()["PropertyTable"]["Properties"]
            if len(props)==1:
                out.update(props[0]);out["status"]="ok"
            else:
                out["status"]="ambiguous"
            break
        except requests.RequestException as err:
            out['error']=str(err)
            time.sleep(2*(1+attempt))
    destination.write_text(json.dumps(out,ensure_ascii=False,indent=2),encoding="utf8")
    return out

def main():
    sheet=next(ROOT.glob("*.xlsx"))
    names=set()
    for condition in ["Live","UV"]:
        df=pd.read_excel(sheet,sheet_name="Figure7_Screen_"+condition)
        good=df.loc[df.Genotype.eq("N2") & df["Drug Administration Stage"].eq("L4") & df["Temperature (ºC)"].eq(20),"Drug"].dropna()
        names.update(n.strip().lower() for n in good)
    names=sorted(names)
    print("Resolving",len(names),"unique names",flush=True)
    with concurrent.futures.ThreadPoolExecutor(max_workers=7) as pool:
        rows=list(pool.map(resolve,enumerate(names)))
    (ROOT/"chemical_structures.json").write_text(json.dumps(rows,ensure_ascii=False,indent=2),encoding="utf8")
    from collections import Counter
    print(Counter(row["status"] for row in rows),flush=True)
if __name__=="__main__":
    main()

