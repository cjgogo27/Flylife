# 停用后甲基化时钟的独立计算

从 GSE326022 的公开处理后矩阵重算人皮肤成纤维细胞的 Skin & Blood DNA 甲基化时钟。仅纳入短期诱导结束、停用两天后采集的样本。三位供者 M55、M68、M79 各有两个 SRSF1 和两个同条件 BFP 技术重复。GEO 登记的平台为 GPL21145（Infinium MethylationEPIC），上传者记录该批次使用 minfi 1.48.0 预处理并提供 Average Beta。本文不从该系列共用的平台号推断具体子版本。[GEO 系列](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE326022) · [平台](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GPL21145)

## 样本映射的证据强度

GSM 记录给出供者、基因、处理条件、技术重复及原始芯片文件名。矩阵列名为 S9、S11、S13、S15、S17、S19、S10、S12、S14、S16、S18、S20。本次按 GEO 系列公布的样本顺序把 S9–S20 对应到 GSM9619347–GSM9619358，按标识连接矩阵列。该映射与原始文件名的芯片条码＋位置排序相容；两个重复位于不同芯片，各供者在每张芯片上均具一对同条件 SRSF1/BFP。公开的 GSM 描述和系列矩阵未给出逐样本 S 编号／GSM 双码表。因此以下逐供者效应是**在这一映射成立时**的结果。[样本映射与得分](sample_scores.tsv)

## 实算结果

压缩矩阵共 97,026,625 字节，含 938,387 行。逐行扫描后，391 个预期时钟 CpG 在每个样本均有数值。直接使用公开的 Horvath 2018 Skin & Blood 系数、截距 −0.447119319 和相应年龄反变换，没有填补缺失位点。12 个样本分三位供者，技术重复仅用于组内汇总。结果为两张芯片内 SRSF1 减去配对 BFP 的年龄评分差，再求均值。[论文扩展图 5](https://www.nature.com/articles/s43587-026-01234-8#Fig11) · [时钟原文](https://doi.org/10.18632/aging.101508) · [固定版本计分逻辑](https://github.com/bio-learn/biolearn/blob/0d714f5a0c0ad5743b6315f3edab1f86112d394f/biolearn/model.py) · [固定系数](https://github.com/bio-learn/biolearn/blob/0d714f5a0c0ad5743b6315f3edab1f86112d394f/biolearn/data/Horvath2.csv)

| 供者 | 公开 beta 原值，年 | 超界值截到 [0,1]，年 | 将该探针在所有样本统一为 0.5，年 |
|---|---:|---:|---:|
| M55 | −8.139 | −8.168 | −8.168 |
| M68 | +2.911 | +2.911 | +2.924 |
| M79 | −7.903 | −7.903 | −7.906 |

同一位点 cg09183146 在 M55 四个样本的处理后 beta 值介于 −0.03137 和 −0.00067，其余位点／样本未出现越界。三种计算口径的方向一致，与原文扩展图 5e 报告的两位下降、一位轻微上升相符。三个数描述已采集细胞的时钟得分变化。供者人数、停用时长、样本映射的不确定性和现有矩阵的上游预处理限制对持久性、机制和寿命的推断。[供者差值](donor_contrasts.tsv) · [超界读数](out_of_range.tsv)

## 如何复跑

只用 Python 标准库。本目录保留与全矩阵相同的 391 个目标位点值，可离线重算。

```sh
python score_methylation.py
```

如需从作者的全矩阵重新提取位点，可下载下列文件并运行第二条命令。全文件 SHA-256 已记入 source_audit.json。

```sh
curl -fL --retry 3 'https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326022/suppl/GSE326022_S9-S20_Processed.txt.gz' -o GSE326022_S9-S20_Processed.txt.gz
python score_methylation.py --matrix GSE326022_S9-S20_Processed.txt.gz
```

计算脚本校验样本集合、芯片内对照配对和所有位点的覆盖。完整压缩矩阵的 SHA-256 为 `790cab72a755946e1d8b81b321177a3336797237f026e14144d6580c028700f0`。本阶段已从上传者处理后的 beta 独立计算时钟分数，未重新实现 IDAT 到标准化 beta 的预处理，也未核对作者每个样本的绝对时钟数值。[审计记录](source_audit.json) · [公开处理矩阵](https://ftp.ncbi.nlm.nih.gov/geo/series/GSE326nnn/GSE326022/suppl/GSE326022_S9-S20_Processed.txt.gz)
