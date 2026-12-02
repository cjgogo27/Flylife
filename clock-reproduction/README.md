# SRSF1 与 Clock 的公开数据复现

这部分重算 Plesa 等研究中人类成纤维细胞的 RNA 年龄预测、候选基因排名、细胞指标、甲基化时钟，以及同一批老龄雌鼠的衰弱和寿命。结果适用于论文研究对象；本项目没有新增供者、动物或临床观测。[论文](https://doi.org/10.1038/s43587-026-01234-8) · [本次计算报告](results/服务器复现报告.md)

| 分析 | 数据与历史结果 | 复跑程序 |
| --- | --- | --- |
| RNA Clock | 1,850 个样本均得到预测。训练集 306 例的平均绝对误差为 3.293 年，论文展示的 105 例留出集为 9.627 年。与发表结果按行核对的 607 条记录最大绝对差为 7.12 × 10⁻⁸ 个模型年龄年。[供者与误差报告](results/clock_results_zh.md) · [逐行预测对照](results/sample_comparison.tsv) | [固定源码、运行器与依赖](clock_pipeline/README.md) |
| 候选排名 | 作者入选的 89 个基因中，SRSF1 的两种排名之和为 226，按该和排序为第 81。完整网络输入尚未恢复。[排名核查](network_ranking/README.md) | [分析脚本](network_ranking/audit_ranking.py) |
| 研究源表 | 19 只小鼠，死亡日龄中位数 GFP 组 778 天、SRSF1 组 886 天，相差 13.88%。细胞层的 6 名独立供者还核对了 SRSF1 与 BFP 的模型年龄差异。[源表结果和限制](study_tables/README.md) | [工作簿验证与衍生表](study_tables/audit_tables.py) |
| 小鼠衰弱与生存联合模型 | 19 只小鼠、293 次纵向测量；重建模型每周平均斜率下降约 42.3%，斜率差的 95% 可信区间跨零。[正式输出](results/joint-model/joint_summary.txt) | [模型假设、参数与命令](study_tables/joint_model/README.md) |
| 停药后 DNA 甲基化 | 12 个样本、3 位供者、391 个时钟位点。逐供者变化方向不完全一致。列号到 GSM 的对应依赖已说明的 GEO 顺序假设。[结果与来源](methylation_check/README.md) | [重算脚本](methylation_check/score_methylation.py) |

## 从仓库复核

以下命令在本目录下执行。Python 和 R 的固定版本分别记录在 [Python 包清单](results/python-freeze.txt)、[R 包清单](results/R-versions-pinned.txt) 和 [Linux Conda 环境](results/conda-explicit.txt)。常规源表和候选排序需要 Python、numpy、pandas、scipy、openpyxl。建议在单独环境中运行，脚本会更新同名分析结果。

```bash
python fetch_source_tables.py
python study_tables/audit_tables.py
python network_ranking/audit_ranking.py
python methylation_check/score_methylation.py
```

`fetch_source_tables.py` 根据出版物源表地址获取七个工作簿并核对 SHA-256，离线机器可用 `--from-directory PATH` 指定已有文件。甲基化脚本默认使用公开矩阵中所需的 391 行。完整处理矩阵可从 GEO 重新取得，下载及校验命令在对应说明中；两个 SOFT 文件仅保留按供者配对所用的系列/样本编号、样本标题和芯片文件名。[工作簿地址与校验值](study_tables/results/provenance.json) · [GEO 数据](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326022)

## 从公开计数重新训练

下载作者 [Zenodo 配套数据](https://doi.org/10.5281/zenodo.23570472) 并保留原 ZIP，MD5 为 `95452c3ad6153afdd8e71c3afb76468e`。在配置好运行器列出版本的 Linux R/Java 环境后，按下列方式运行。CPU 即可。

```bash
git clone https://github.com/saschajung/Clock.git upstream-clock
python clock_pipeline/reproduce.py --repo upstream-clock --zip /path/to/Datasets_PlesaEtAl2026_NatAging.zip --run clock-run
```

运行器内部按 `1c42fb6841e13b81efbdef76e0d1c082c75d9405` 固定提交训练。已训练的 H2O 模型、可迁移 MOJO 和冻结 SVA 参考可供下载和复用。[冻结模型与校准数据](frozen-model/README.md)给出版本、校验值及加载方式。原始训练文件的标识见[模型工件校验值](results/trained-model-artifacts.sha256)。重训产生的临时标识、模型文件名和序列化字节可能随运行而变，复核依据是逐样本预测和供者对照。衰弱模型可用[已记录的独立配置](study_tables/joint_model/README.md)重新生成全部后验抽样。

