# 冻结的 RNA 年龄时钟

本目录保存来自同一轮训练的 H2O 3.44.0.3 广义线性模型、基因长度、TPM 归一化基因及训练/测试划分。人类成纤维细胞 RNA 原始计数先转换为 log-TPM，再通过冻结的 SVA 参考进行批次校正。H2O 最后接收 292 个基因特征与文库类别，输出需依照上游代码作 Horvath 逆变换，才能得到以年表示的模型年龄。[应用方法](../clock_pipeline/README.md) · [原作者的固定源码](https://github.com/saschajung/Clock/blob/1c42fb6841e13b81efbdef76e0d1c082c75d9405/ApplyNewData.R)

| 文件 | 用途 |
| --- | --- |
| `GLM_model_R_1796117723178_1` | 本次运行实际保存的 H2O 原生模型；使用相同 H2O 版本加载。 |
| [MOJO 压缩包](GLM_model_R_1796117723178_1.zip) | 从原生模型直接导出的可迁移模型，仅负责批次校正之后的预测阶段。 |
| [可读系数表](glm-coefficients.tsv) | 295 项系数，含截距、两项文库编码和 292 个基因。 |
| `GeneLengths.rds`、`GenesForTPMNorm.rds`、`TrainTestSamples.RData` | TPM 计算及本次训练的划分。 |
| `SVAModel.RData` | 训练时冻结的 fsva 参考，含 306 个已发表训练样本、12,778 个基因的参考矩阵和 SVA 参数。下载到本目录后，既有 R 入口可直接加载。 |
| `AllSamples_raw.rds`、`Applied.rds`、`EnsemblIdToSymbol_Sep2025.rds` | 药物回放用的 20 个公开校准样本的计数与参考预测，以及关联基因符号的映射。20 个样本只用于技术校准。 |

在本目录执行以下命令获取 SVA，校验成功后使用。若已有同名文件，请先用 SHA-256 判断是否为本次模型所需的版本。[固定版本 SVA 文件](https://github.com/cjgogo27/Flylife/releases/download/research-2026-12-02/SVAModel.RData)

```bash
curl --fail --location --output SVAModel.RData https://github.com/cjgogo27/Flylife/releases/download/research-2026-12-02/SVAModel.RData
printf '%s  %s\n' '6a4202a78282800f4defde26798ceed3185f85be81fa985d6961ca8135a40b62' SVAModel.RData | sha256sum -c -
```

核验使用 H2O R 客户端分别加载原生模型和导出的 MOJO。对三个专用于格式对照的测试输入（按基因顺序取全零、正弦或 0.5×log1p），两种格式输出的最大绝对差为 0。这些测试值只检验序列化前后是否一致。真实研究数据的逐样本误差和留出集性能可分别核查。[格式对照](mojo-parity.tsv) · [公开研究数据结果](../results/clock-reproduction.json)

