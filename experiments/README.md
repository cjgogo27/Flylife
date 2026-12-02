# 药物研究实验索引

各目录保存对应实验的采样范围、比较条件、原始或整理后的测量和可复算结果。

| 研究 | 数据、输出与程序 |
| --- | --- |
| 两轮结构改动与已发表药物证据 | [总体报告](抗衰老药物迭代与验证.md)、[DL001 选择性](selectivity/README.md)、[母药及类似物寿命比较](functional/README.md)、[组合生存结果](combination-survival/README.md) |
| 冻结模型重算转录组年龄 | [原有药物读数](existing-clock/README.md)、[外部供者结果](external-clock/results/primary_summary.tsv)、[化合物组合 Clock](cocktails/README.md) |
| 回顾性主动选药 | [研究设计与历次回放](active-learning/README.md) |
| 第三阶段分子设计、动物健康及寿命比较 | [总报告](round3/第三轮药物探索与统计验证.md)、[几何](round3/design/README.md)、[DL001 代谢](round3/dl001-metabolism/README.md)、[小鼠组合](round3/mouse-combination/README.md)、[曲美替尼组合](round3/trametinib-survival/README.md)、[线虫组合](round3/worm-combinations/README.md) |
| 自动提出候选、回放实测数据和评估 | [飞轮实验、审计和独立复核](rsi-loop/README.md)、[新分子的验证与模型训练](rsi-loop/验证与训练.md) |

## 重算公开 Clock 数据

从仓库根目录运行以下脚本。两者共用 [冻结模型与校准样本](../clock-reproduction/frozen-model/README.md)。在 Linux 上使用 Clock 的 R、Java、H2O 和 sva 环境，Python 还需 NumPy、pandas、RDKit 与 Pillow。可通过 `RSCRIPT` 和 `PYTHON` 指定解释器，`CLOCK_MODEL_WORK` 可指向具有相同校验和的冻结输入。外部处理重建 `fixture/counts.tsv` 与 `fixture/manifest.tsv` 并重算已发表的四名独立供者校准差异。

```bash
bash experiments/external-clock/scripts/replay.sh
bash experiments/cocktails/scripts/run.sh
```

## 已发表附件

DL001 原始 Excel 为 386,504,926 字节，SHA-256 为 `22367646420d08389f4f88375789f2455d40090c4cee30c97d6c629fba24cbce`。本仓库保留从该原件提取的工作表和逐鼠读数，支持直接核算；另有程序可重新提取。开放数据归原论文作者所有，沿用其原有许可和引用要求。[原始 Excel](https://pmc-oa-opendata.s3.us-east-1.amazonaws.com/PMC6642166.1/41467_2019_11174_MOESM3_ESM.xlsx) · [工作表提取程序](selectivity/fetch_source.py)

曲美替尼生存论文全文 PDF 可由源文件下载脚本恢复，已发表统计量和本项目计算结果见[生存比较](round3/trametinib-survival/README.md)。回放账本只包含已发表的结果或数值层面的模型预测。仓库仅保留正式细胞测量水位与待测单的导出快照，初始化收件箱会创建本地数据库。
