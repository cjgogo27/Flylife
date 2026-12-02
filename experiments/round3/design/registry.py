"""Audit PubChem exact InChIKey and connectivity-only matches, retaining raw HTTP replies."""
import csv,json,time,datetime,threading
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests

root=Path(__file__).resolve().parent
out=root/"results"
archive=root/"source"/"registry"
archive.mkdir(exist_ok=True)
def rows(path):
    with path.open() as f:return list(csv.DictReader(f,delimiter="\t"))
panel={}
for row in rows(out/"structures.tsv")+rows(out/"vicinal"/"structures.tsv"):
    name=row["id"]
    if name in panel:assert panel[name]["InChIKey"]==row["InChIKey"]
    panel[name]=row
base="https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/"
lock=threading.Lock(); last=0.0
def throttled():
    global last
    with lock:
        pause=max(0.0,0.40-(time.monotonic()-last))
        time.sleep(pause); last=time.monotonic()
def query(kind,loc,row):
    f=archive/(kind+"_"+loc+".json")
    if f.exists():
        val=json.loads(f.read_text())
        if val['status'] in ('match','no_record'): return val
    if kind=="full":
        url=base+"inchikey/"+row["InChIKey"]+"/cids/JSON"
        params={}
    else:
        url=base+"fastidentity/smiles/cids/JSON"
        params={"smiles":row["isomeric_SMILES"],"identity_type":"same_connectivity"}
    for i in range(4):
        throttled()
        try:
            r=requests.get(url,params=params,timeout=(10,45))
            try: raw=r.json()
            except ValueError: raw={"response":r.text[:250]}
            cids=raw.get("IdentifierList",{}).get("CID",[])
            status="match" if r.status_code==200 and cids else "no_record" if r.status_code==404 and raw.get("Fault",{}).get("Code")=="PUGREST.NotFound" else "error"
            val=dict(date_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),status=status,http=r.status_code,cids=cids,
                     url=r.url,reply=raw)
        except requests.RequestException as ex:val=dict(status="error",http=None,cids=[],url=url,error=repr(ex))
        if val["status"]!="error":break
        time.sleep(i+1)
    f.write_text(json.dumps(val,indent=2)+"\n")
    return val
jobs={}
for row in panel.values():
    jobs[("full",row["InChIKey"])]=row
    jobs.setdefault(("connectivity",row["connectivity_block"]),row)
with ThreadPoolExecutor(2) as pool:
    fs={k:pool.submit(query,*k,row) for k,row in jobs.items()}
    info={k:f.result() for k,f in fs.items()}
output=[]
for row in panel.values():
    full=info["full",row["InChIKey"]]
    conn=info["connectivity",row["connectivity_block"]]
    output.append(dict(id=row["id"],InChIKey=row["InChIKey"], connectivity=row["connectivity_block"],
       full_status=full["status"],full_cids=",".join(map(str,full["cids"])),connectivity_status=conn["status"],
       connectivity_n=len(conn["cids"]),connectivity_cids=",".join(map(str,conn["cids"]))))
with (out/"pubchem.tsv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=output[0].keys(),delimiter="\t");w.writeheader();w.writerows(output)
for r in output:print(r["id"],r["full_status"],r["full_cids"],r["connectivity_status"],r["connectivity_n"])
for name,cid in {"sirolimus":"5284616","everolimus":"6442177","C3_linear":"11614966"}.items():
    matched=next(r for r in output if r["id"]==name)
    assert cid in matched["full_cids"].split(",") and cid in matched["connectivity_cids"].split(",")
assert not any("error" in (r["full_status"],r["connectivity_status"]) for r in output)
