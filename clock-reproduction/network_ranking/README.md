# 候选基因排序复核

## 本次计算

输入是论文补充表 3 的原始 Excel 文件。脚本固定并校验源文件 SHA-256，读入所有基因行，将作者标记为 NA 的单元格保留为空，按行重算两个年龄模型的排名和，再按 Borda 和对 89 个已入选候选做描述性排序。每项结果都可在本目录重跑。

```sh
python -m pip install openpyxl
python ../fetch_source_tables.py
python audit_ranking.py
```

| 结果文件 | 内容 |
|---|---|
| [screen_library.tsv](results/screen_library.tsv) | 补充表 3 的 93 个单基因行，以及重算的 Borda 值、匹配状态和入选候选内排名，保留来源顺序、原始网络得分和缺失值。 |
| [selected_candidates.tsv](results/selected_candidates.tsv) | 仅 89 个作者标记为 Candidate 的条目，按两排名和由小到大排列；并列使用相同名次。 |
| [audit.json](results/audit.json) | 样本数、两种评分分层、缺失排名、SRSF1 实际数值和输入校验信息。 |

补充表记录了 89 个候选（78 个 DEG，11 个 nonDEG）和 4 个单基因对照。作者还用了 OSKM 和 BFP 两项，论文所称的 95 个筛选条目与表内 93 个单基因行口径不同。DEG 表示至少在一个年龄模型中存在差异表达。[扩展图 3](https://www.nature.com/articles/s43587-026-01234-8#Fig9) · [补充表 3](https://www.nature.com/articles/s43587-026-01234-8#MOESM6)

92 行同时给出年龄分组排名与按十年分组排名。全部 92 行都能精确复算作者的 Borda 值。ATG5 的第二个排名和 Borda 同在源表中缺失。SRSF1 的两个网络分数是 95,500 和 479,000，对应排名为 73、153，和为 226。若将已入选的 89 个候选按这一和排列，SRSF1 并列规则下排第 81。该名次只描述已入选名单内的相对位置，226 是分数。任何一个数都不能直接用作寿命效应量或全基因组排名。

## 还原全网络的条件

上游固定版本的 `network_scoring/network_scoring.ipynb` 是 R notebook。它读取两件东西：基于人类 Ensembl ID 的 STRING 方阵和差异表达分数。固定提交包含代码与 `DEGscores_demo.csv` 示例。该 notebook 提供的循环只对分数输入中的基因迭代，所以也需要核对论文生成 nonDEG 名单所用的扩展逻辑。原版 notebook 的 Git blob 为 `408c201b4445a68cab293d876bd02ede7038119f`。[固定版本代码](https://github.com/pranamanam/STAMPScreen/blob/1a22bb9a5e0016cd066b993aea7488b8dc140783/network_scoring/network_scoring.ipynb)

已检查该提交的整棵文件树及作者 Clock 配套 Zenodo 压缩包的目录。后者含 Fleischer 计数和供者元数据；所核清单未见原版 `STRINGedgematrix_all_ensembl.csv`、两套完整的研究用 DEGscore 输入表或原版全网络输出。补充表 3 仅含实际纳入的单基因条目。用该表的 93 个基因直接构造网络会删掉其余节点，无法复核发表的网络分数。要精确复算，应取得作者使用的网络和 DEGscore 输入，或核实数据库版本、ID 映射、差异表达模型、过滤规则、DEG/nonDEG 计分和并列处理，再从完整表达和网络数据重建。当前结果标为“作者名单与排名和已复核，完整网络分数未独立重建”。[作者数据](https://doi.org/10.5281/zenodo.23570472) · [上游文件树](https://github.com/pranamanam/STAMPScreen/tree/1a22bb9a5e0016cd066b993aea7488b8dc140783) · [STRING 下载](https://string-db.org/cgi/download)

输入文件 SHA-256 为 `4bf40d95058d6d60e76cc203282448a28659cf5ae0b49d63a18f3a331fce4ece`。下载位置见[出版社原始附件](https://static-content.springer.com/esm/art%3A10.1038%2Fs43587-026-01234-8/MediaObjects/43587_2026_1234_MOESM6_ESM.xlsx)。
