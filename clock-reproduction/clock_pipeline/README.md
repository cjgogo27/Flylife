# Clock 复现运行器

适用于已有 Git 工作树和作者原版 Zenodo 压缩包的 Linux 主机。运行器会提取提交 `1c42fb6841e13b81efbdef76e0d1c082c75d9405`，校验数据包，创建独立结果目录，并逐阶段保留日志和检查点。原工作树可以已有本地修改。GPU 不参与计算。[作者代码](https://github.com/saschajung/Clock/tree/1c42fb6841e13b81efbdef76e0d1c082c75d9405) · [数据包](https://doi.org/10.5281/zenodo.23570472)

## 新运行

安装作者列出的版本（R 4.2.1、sva 3.46.0、H2O 3.44.0.3、DESeq2 1.38.3 等），另需可供 H2O 使用的 Java 运行时及 Python 3.8+。完整版本清单在 `environment.R`。若分析环境存在版本差异，程序默认在建模前列出差异。明确接受替代环境时可添加 `--allow-version-differences` 并使用另一个结果目录。默认严格模式与替代运行各自记录在 manifest 中。

```bash
python3 /path/to/clock_pipeline/reproduce.py \
    --repo /path/to/upstream/Clock \
    --zip /path/to/Datasets_PlesaEtAl2026_NatAging.zip \
    --run /path/to/new-run
```

仅准备输入时加 `--prepare-only`。随后用相同的输入与目录重跑即可继续。每个阶段生成一个 `.log`，完成才写 `.done`。程序异常退出后若留下 `.running`，须先确认对应进程已经结束。输入准备中断时使用新的空目录。

作者训练脚本中已固定七类生物过程，完整流程也会运行作者的过程筛选步骤并导出实际选出的名单。对两份清单的比较会写入 `comparison.json`。作者的训练代码计算了年龄权重，最终传给模型的列是全 1；此处保持源码行为。训练和应用的最大 H2O Java 堆为 12 GB，R、系统及矩阵另需内存。无图形服务器上移除一处交互式 `View`，保存并传递实际训练生成的模型路径。各阶段使用单独名称和端口的 H2O 实例。作者的四个原始 R 脚本保留在运行目录，可与对应 `run_*.R` 逐行比较。

## 已有运行的逐样本比较

如果用户已通过原始脚本获得同一轮的 `Applied.rds`、`AllSamples_meta.rds` 和 `TrainTestSamples.RData`，可以直接导出，跳过重新训练。

```bash
Rscript --vanilla /path/to/clock_pipeline/postprocess.R /path/to/work
python3 /path/to/clock_pipeline/verify.py /path/to/work
```

导出保留每行原始样本预测和训练、测试或应用角色。图 1c 的测试集按作者说明剔除 Fleischer 和 LIB049469，原图未提供各行样本 ID，故按群体人数、平均及中位绝对误差、均方根误差比较。图 2d 和 3a 按样本 ID 配对，校验供者、干预、传代和重复号。补充表 4 共 480 行，用同一初筛批次的供者、干预、传代和重复号配对。缺失和多重匹配记录在 `sample_comparison.tsv` 中。各表覆盖率和具体误差见 `comparison.json`。代码不会将执行成功自动解读为论文数值已复现。

`reference/` 来自四份论文工作簿。按本地文件名下载源表后可用 `python3 prepare_reference.py <工作簿目录>` 重建，需要 openpyxl。[论文源表](https://www.nature.com/articles/s43587-026-01234-8#Sec41)
