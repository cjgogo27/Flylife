from pathlib import Path
import hashlib,zipfile,json
from argparse import ArgumentParser
from shutil import copy2
parser=ArgumentParser();parser.add_argument("output",type=Path);args=parser.parse_args()
root=Path(__file__).resolve().parent
out=args.output
out.mkdir(parents=True,exist_ok=True)
dirs=['design','worm-combinations','mouse-combination','dl001-metabolism','trametinib-survival']
chosen=[]
for name in dirs:
 for path in sorted((root/name).rglob("*")):
  if not path.is_file() or "__pycache__" in path.parts or path.suffix in {'.pyc','.pdf'}: continue
  if name=="trametinib-survival" and (path.name.startswith("page") or path.name in {"source_fig.py","find_data.py","read_figure.py","figure2.png","extended2.jpg","paper.xml"}):continue
  chosen.append(path)
chosen.extend([root/'paired_power.py',root/'paired_power.tsv'])
checks={p.relative_to(root).as_posix():hashlib.sha256(p.read_bytes()).hexdigest() for p in chosen}
target=out/'第三轮实验复核包.zip'
with zipfile.ZipFile(target,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
 for p in chosen:z.write(p,p.relative_to(root).as_posix())
 z.writestr("checksums.json",json.dumps(checks,indent=2,ensure_ascii=False))
with zipfile.ZipFile(target) as z:
 assert z.testzip() is None
 for f,digest in checks.items():assert hashlib.sha256(z.read(f)).hexdigest()==digest
 for f in ['design/full-scaffold/results/verdict.json','design/full-scaffold/README.md','dl001-metabolism/sharper_bounds.json','trametinib-survival/reported_comparisons.tsv','mouse-combination/selected_mice.tsv','worm-combinations/fly_independent_single_trial_check.json' ]:
  assert f in checks,f
copy2(root/'design/results/all_structures.sdf',out/'第三轮分子结构.sdf')
copy2(root/'design/results/C40_stereopairs.png',out/'第三轮结构对照图.png')
print("verified",len(chosen),"files", target.stat().st_size,hashlib.sha256(target.read_bytes()).hexdigest())

