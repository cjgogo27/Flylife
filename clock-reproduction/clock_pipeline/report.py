"""Summarize a Clock run after verify.py. No third-party packages are required."""
import argparse
import csv
import json
import re
from collections import defaultdict
from pathlib import Path
from statistics import mean

DONORS = {"AG12657": "M55", "AG06294A": "M65", "AG09697": "M67",
          "AG13369": "M68", "AG12587": "M69", "AG16359": "M79"}
LIMIT = re.compile(r'reached.{0,40}(?:max(?:imum)?[ _](?:number of )?iterations?|iteration limit)|'
                   r'(?:iteration limit|max(?:imum)?[ _](?:number of )?iterations?).{0,40}(?:reached|exceeded)|'
                   r'failed to converge|did not converge|not converged', re.I)


def matched_contrasts(rows):
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        gene = "BFP" if r["Gene"] in ("BFP", "mTagBFP2") else r["Gene"]
        if gene in ("SRSF1", "BFP"):
            groups[(r["panel"], r["Line"], r["Passage"])][gene].append(r)
    results = []
    for (panel, line, passage), g in groups.items():
        if "SRSF1" not in g or "BFP" not in g:
            continue
        def contrast(field):
            return mean(float(r[field]) for r in g["SRSF1"]) - mean(float(r[field]) for r in g["BFP"])
        original = contrast("published")
        value, diff = "未配齐", "—"
        if all(r["status"] == "matched" for subgroup in g.values() for r in subgroup):
            fit = contrast("recalculated")
            value, diff = f"{fit:+.4f}", f"{fit-original:+.6g}"
        results.append([panel, DONORS.get(line,line), passage, f"{len(g['SRSF1'])}/{len(g['BFP'])}",
                        f"{original:+.4f}", value, diff])
    return sorted(results, key=lambda r: (r[1], ("2d", "S4", "3a").index(r[0]), r[2]))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("--log", type=Path, action="append", default=[], help="R or H2O log; repeatable")
    args = p.parse_args()
    work = args.work
    comparison = json.loads((work / "comparison.json").read_text(encoding="utf-8"))
    with (work / "sample_comparison.tsv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    lines = ["# Clock 重建结果核查", "", "## 图 1c 年龄预测", "",
             "| 队列 | 来源 | 样本数 | 平均绝对误差（年） | 中位绝对误差（年） | 均方根误差（年） |",
             "|---|---|---:|---:|---:|---:|"]
    for group in ("Train", "Test"):
        for key, label in (("model_fig1c", "论文图 1c"), ("model_recalculated", "本次重建")):
            d = comparison[key][group]
            cells = [group, label, str(d['n'])]
            for metric in ("mean_absolute_error_years", "median_absolute_error_years", "root_mean_squared_error_years"):
                cells.append(f"{d[metric]:.6f}" if metric in d else "—")
            lines.append("| " + " | ".join(cells) + " |")
    lines += ["", "测试集按作者说明排除 Fleischer 与 LIB049469 文库。图 1c 源表未列逐行样本编号，此处按队列比较。", "",
              "## 已发表预测的逐行覆盖与误差", "",
              "| 来源 | 成功配对 / 源表行数 | 平均绝对差（年） | 最大绝对差（年） |","|---|---:|---:|---:|"]
    for panel, d in comparison["per_panel"].items():
        fmt = lambda x: f"{x:.9g}" if x is not None else "—"
        lines.append(f"| {panel} | {d['matched']}/{d['published_rows']} | "
                     f"{fmt(d['mean_absolute_discrepancy_years'])} | {fmt(d['max_absolute_discrepancy_years'])} |")
    lines += ["", "## 同一供者的 SRSF1 减去 BFP", "",
              "按来源、供者及传代匹配并取各组平均。图 3a 的这两种处理在同一诱导条件下。负值表示模型预测年龄较低。以下均以模型输出的年为单位。图 2d、3a 原图另有各自归一化口径。", "",
              "| 来源 | 供者 | 传代 | SRSF1/BFP 行数 | 源表差值 | 本次重建差值 | 重建减源表 |",
              "|---|---|---:|---:|---:|---:|---:|"]
    lines.extend("| " + " | ".join(row) + " |" for row in matched_contrasts(rows))
    lines += ["", "M65 在图 2d 中有一个 BFP 对照，在补充表 4（S4）同条件有两个。两套结果并列。初筛与验证阶段有重复供者。", "",
              "## H2O 迭代诊断", ""]
    logs = args.log or [f for f in [work / "TrainClock.log", work / "SelectProcesses.log"] if f.is_file()]
    hits = 0
    for log in logs:
        with log.open(encoding="utf-8", errors="replace") as f:
            for n, line in enumerate(f, 1):
                if LIMIT.search(line):
                    lines.append(f"- {log.name} 第 {n} 行：{line.strip()[:500]}")
                    hits += 1
    if hits:
        lines.append("\n明确的达到上限告警应随结果保留。日志未标明主模型、交叉验证折或 λ 子模型时，归属记为未指明。")
    else:
        lines.append("在提供的日志里未检出上限或未收敛告警。" if logs else "未提供 H2O 训练日志。")
    lines += ["", "仅凭迭代历史有 26 行无法判定触及上限。模型成功保存及预测接近源表，各自支持可用性与数值一致性；是否达到优化收敛条件需要独立诊断。主结果保留作者参数；若另行提高上限，应作为单独的敏感性分析。 [H2O GLM 文档](https://docs.h2o.ai/h2o/latest-stable/h2o-docs/data-science/glm.html)", ""]
    out = work / "clock_results_zh.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(out)


if __name__ == "__main__":
    main()

