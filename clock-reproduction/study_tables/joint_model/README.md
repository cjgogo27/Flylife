# 图 6d 纵向衰弱与生存联合模型

作者机构库提供正式论文全文。方法在 PDF 第 14 页（“Mouse healthspan and lifespan analysis”），结果在第 9 页，图注见图 6d。公开的统计软件记录确认版本。[机构库全文](https://orbilu.uni.lu/bitstream/10993/69366/1/Plesa_et_al_NA_2026.pdf) · [图 6](https://www.nature.com/articles/s43587-026-01234-8/figures/6) · [Reporting Summary](https://www.nature.com/articles/s43587-026-01234-8#MOESM2)

## 原作者写明的规格

纵向响应为每只鼠的衰弱得分。自第 86 周起建模，此前两个适应期时间点被除去。纵向子模型固定效应为组别、距起点的周数和两者的交互；逐鼠随机截距和斜率，协方差结构为对角。初始化使用 nlme 3.1-164 的 REML。死亡时间使用 survival 3.8-3 的 Cox 子模型，死亡风险与当时的隐含衰弱水平关联。联合拟合用 JMbayes2 0.5-7；2,000,000 迭代、100,000 热身、每 10 次保留 1 次。论文报告各参数 R-hat 约为 1。作者给出的后验平均斜率为 GFP 组每周 0.086 分、SRSF1 组每周 0.048 分，由此算出约 44% 的斜率降幅。

## 本次输入和可验证部分

本目录的两个 CSV 都从官方 Source Data Fig. 6 的 6d 工作表导出。`frailty_long.csv` 有 19 个体、293 个纵向观测，各鼠的最早年龄都是第 86 周。`frailty_subjects.csv` 有 19 个体、19 个死亡事件、以周计的随访时长及组别。以同一工作表映射 A 至 SRSF1、B 至 GFP，按 mouse 对齐两表。图注明确最后一次取值从图中显示的均值点排除；从第 86 周开始的公开分析表已经终止在每只动物死亡前。本次采用工作表提供的观测，不再擅自删除末行。补充表 6 只有各临床分项的统计量；不能当成另一份完整的联合模型逐鼠输入。

`fit_longitudinal.py` 用 SciPy 独立计算上述 **REML 纵向初始化**；输出在 `longitudinal_initialization.json`。它没有引入生存子模型，数值不能替代后验斜率。两份 CSV 可直接作为 R 程序的输入。

## 可运行的联合模型重建

在本目录运行。每次使用一个新的输出文件夹，避免将短链诊断和正式输出混用。

```bash
Rscript fit_joint.R pilot pilot_output
Rscript fit_joint.R publication publication_output
Rscript read_posterior.R publication_output
```

R 程序会核实 `nlme==3.1-164`、`survival==3.8-3`、`JMbayes2==0.5-7` 并使用其运行依赖。JMbayes2 的归档源码可从下文 CRAN 链接下载。先保存子模型、软件版本与链设置，再运行联合模型并生成后验摘要及 RDS。3,500 次的 pilot 仅用于确认流程可运行；正式设置按包的参数含义将 2,000,000 解释为每链迭代数。

**能够还原方法，但无法保证精确重现原后验链。** 可获取的最终方法、报告摘要和同行评议说明没有给出 Cox 的完整协变量公式、具体先验覆盖项、链数、随机种子、初始化和完整原始拟合调用。工作表虽有基线体重，单凭它在表内不能判定进了 Cox 公式。本次选择 Cox 基线协变量仅含治疗组，当前 FI 通过 `value(frailty)` 关联；用 0.5-7 归档包的三链、seed 123 和先验等默认值。论文 Code availability 指向转录组年龄和网络评分两个仓库，未列出衰弱联合拟合代码或原始后验链。获得原作者脚本、过滤掩码和版本信息后，才能把这些假设逐个比对。[JMbayes2 归档](https://cran.r-project.org/src/contrib/Archive/JMbayes2/JMbayes2_0.5-7.tar.gz) · [论文代码说明](https://www.nature.com/articles/s43587-026-01234-8#code-availability)

判读时保留两组后验斜率、由两组均值导出的相对降幅、95% 可信区间和 R-hat。联合模型的点估计可能受到 Cox 公式、时间轴和先验影响，单凭结果接近 44% 无法确定完全复现。

## 下载本次后验抽样

固定版本提供全部 13 个已保存的数值参数块及三条链。12 个块每条链各保存 190,000 次抽样，模型对象的随机效应块 `b` 每条链只保存一个 19×2 切片。导出保留每个块的维度、参数名和抽样索引，已逐值比对原模型，并从后验均值重算两组每周衰弱斜率，分别为 0.08308438 与 0.04797330。使用基础 R 即可读取。完整数据文件大小 98,292,693 字节，SHA-256 为 `8879792cfb5405807cd7a678f9489cd93530d490603ac18c2040fa194bfc49c1`。[下载本次抽样](https://github.com/cjgogo27/Flylife/releases/download/research-2026-12-02/mouse-frailty-posterior-draws.rds) · [从重拟合对象导出抽样](export_draws.R)

```r
draws <- readRDS("mouse-frailty-posterior-draws.rds")
slopes <- Reduce("+", lapply(draws$betas1, colMeans)) / length(draws$betas1)
gfp <- unname(slopes["week_from_start"])
srsf1 <- gfp + unname(slopes["week_from_start:treatmentSRSF1"])
c(GFP = gfp, SRSF1 = srsf1)
```
