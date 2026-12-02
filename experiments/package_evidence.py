from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import json, hashlib
root=Path(__file__).resolve().parent
out=root/"附件"; out.mkdir(exist_ok=True)
branches=["external-clock","combination-survival","existing-clock","functional","selectivity","cocktails"]
with ZipFile(out/"计算复核包.zip","w",compression=ZIP_DEFLATED,compresslevel=6) as z:
    for branch in branches:
        for p in sorted((root/branch).rglob("*")):
            if not p.is_file() or "__pycache__" in p.parts or p.suffix==".pyc": continue
            # The raw 386 MB workbook is available through the DOI. The relevant verified worksheets are included.
            if p.stat().st_size>200_000_000 or p.name in {"ebi","geo","info"}: continue
            z.write(p,p.relative_to(root).as_posix())
    z.writestr("使用说明.txt","原始数字核对与脚本按实验分类。外部 Clock 使用原项目训练权重，在服务器 small-molecule-iteration 目录运行 bash scripts/replay.sh。本压缩包不含已部署的 R 环境和冻结模型。selectivity 中的精简工作表来自原论文源文件，完整文件可用目录内脚本取得。各独立实验的操作见其 README 或脚本。\n")
with ZipFile(out/"计算复核包.zip") as z:
    assert z.testzip() is None
    names=set(z.namelist())
    for name in ["external-clock/scripts/replay.sh","external-clock/results/round2_candidate.sdf","selectivity/replicate_selectivity.tsv","functional/functional_results.json","cocktails/results/line_deltas.tsv","combination-survival/median_bounds.tsv"]: assert name in names,name
print("verified",len(names),"archive members", (out/"计算复核包.zip").stat().st_size,"bytes")

