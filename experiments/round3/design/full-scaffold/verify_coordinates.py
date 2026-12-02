"""Verify packaged 3D poses independently by re-measuring distances without a force field."""
from pathlib import Path
import csv,gzip,json
import numpy as np
from rdkit import Chem
root=Path(__file__).resolve().parent;out=root/"results"
def rows(f):
    with (out/f).open() as h:return list(csv.DictReader(h,delimiter="\t"))
data={"_".join(r[x] for x in ("template","face","seed","cap_conf","rotation")):r
      for r in rows("relaxations.tsv") if r["status"]=="ok"}
indices={(r["template"],r["face"],r["seed"]):(int(r["site_idx"]),int(r["terminal_O_idx"])) for r in rows("anchor_map.tsv")}
seen=set();sdf_err=[]; xyz_err=[]
with gzip.open(out/"all_converged_full_poses.sdf.gz","rb") as f:
    for m in Chem.ForwardSDMolSupplier(f):
        assert m is not None
        name=m.GetProp("_Name");r=data[name]
        assert name not in seen;seen.add(name)
        assert Chem.MolToInchiKey(m)==r["geometry_key"]
        x=m.GetConformer().GetPositions()
        i,j=indices[r["template"],r["face"],r["seed"]]
        d=float(np.linalg.norm(x[i]-x[j]))
        sdf_err.append(abs(d-float(r["dOO"])))
        u=np.array([float(r["ether_"+v]) for v in "xyz"]);v=np.array([float(r["hydroxyl_"+v]) for v in "xyz"])
        xyz_err.append(abs(float(np.linalg.norm(u-v))-float(r["dOO"])))
assert seen==set(data) and max(sdf_err)<2e-4 and max(xyz_err)<1e-12
record=dict(poses=len(seen),maximum_roundtrip_sdf_distance_difference_A=max(sdf_err),
            maximum_tsv_coordinate_distance_difference_A=max(xyz_err))
(out/"coordinate_check.json").write_text(json.dumps(record,indent=2)+"\n")
print(record)
