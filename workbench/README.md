# Longevity Lab · 早期长寿研究工作台

一个可在本机运行的研究原型：连接公开证据、整理药物及非药物干预、生成可审查的研究计划，利用固定评估器改进研究排序策略。默认运行只需要 Python，无 API 密钥、无云端账户、无付费调用。

**当前优化的是研究软件的策略，不是已经被验证的延寿效果。** 这里的 RSI 是受约束的参数自我改进：排序权重、变异步长与搜索算子选择会根据反馈调整。它不重写自己的评估器，也未实现通用自主代码改写、分子生成或自动实验。

## 运行

在 PowerShell 中：

```powershell
Set-Location workbench
python run.py
```

打开 [本地工作台](http://127.0.0.1:8791/)。也可以运行 `start.ps1`。仅监听本机；终端中的 Ctrl+C 停止服务。端口独占；如已被使用，可通过 `--port` 指定另一个本机端口。

## 已有能力

- **候选与证据**：12 个药物、生活方式及生物干预方向，16 篇原始研究，逐项显示物种、终点、阴性/混合结果和转化缺口。
- **真实实验目录**：官方 DrugAge 下载的首个快照包含 3423 条记录、1046 个化合物、664 个唯一 PMID、38 个物种。保留来源、许可和哈希；不跨研究平均寿命百分比。唯一 PMID 数不等于独立重复实验数。
- **实时文献检索**：Europe PMC 公共接口，最多返回 8 条文献，缓存 24 小时。未核验的新检索结果不会自动改变证据评分；服务不可用时明确报告。
- **策略改进循环**：每代提出 4 个候选策略，在训练集筛选，开发集和固定完整性检查控制晋升；保留集仅在每轮结束后报告。
- **可复现与恢复**：随机种子、基准/数据哈希、每代事件、SQLite 持久化、版本谱系回滚、停止、导出与本地审计链。
- **研究计划**：基于证据缺口生成研究问题、对照、终点、证伪条件和分析原则。使用透明模板，尚未接入 LLM 生成新假设。
- **外部结果回写**：候选详情中可记录来源、物种、终点、正/负/混合/不确定结果、局限和具名审阅者；自动汇总研究缺口，保留原始评分，等待可核验的标注修订。
- **OpenEvolve 兼容层**：已实现受限 `POLICY` 评估器，仅解析字面量，不执行候选代码；模型驱动模式需另行配置，见 [集成说明](integrations/README.md)。

## 自我改进如何运作

```text
固定证据/数据版本 → 当前排序策略 → 4 个有边界的变异提案
                                      ↓
                            train 筛选 + dev 评估
                                      ↓
               来源约束 / 风险方向 / 基准完整性等固定检查
                                      ↓
                更好才晋升；否则保留旧版 → 调整搜索方式
                                      ↓
                          运行结束后报告 holdout
```

基准有 128/80/96 个 train/dev/holdout 合成偏好对，标签来自公开的人工研究质量规则。分数衡量对该规则的拟合，**不是医学预测准确率**。公开合成数据、重复查看保留集以及主观特征都限制外推；高分不能证明发现了更好的干预。

每个候选的 0–100 分是研究优先级。`human_evidence` 反映人体相关证据存在程度，不能等同人体寿命获益；风险和不确定性越高，优先级降低。没有可追溯来源或缺失特征时会限制评分。完整解释见 [证据说明](docs/EVIDENCE.md)。

## 命令行

服务与命令行共享一个数据库时只能有一个写入进程。若服务正在运行，请通过页面操作，或用 `--database runtime/another.sqlite3` 创建独立实验。

```powershell
python run.py evolve --iterations 80 --seed 42
python run.py report --output runtime/research-report.json
python run.py verify
python run.py search --query "rapamycin AND aging"
python scripts/sync_drugage.py
python -m unittest discover -s tests -v
```

默认数据保存在 `runtime/lab.sqlite3`，DrugAge 快照在 `runtime/drugage.json`。`data/seed.json` 是已策展的固定种子；数据库和生成报告不会覆盖它。进化可在页面中停止；停止的运行保留日志但不替换当前策略。回滚沿实际父版本返回，支持回滚后创建新分支。审计链可发现本地意外改动，不是第三方防篡改认证。

## 接下来如何接近真正的干预发现

1. **建立独立评价**：请领域专家盲评研究排序，固定留出集；在外部文献和前瞻性结果上评价校准、复现与负结果识别。
2. **接入专门模型**：按任务引入 DeepChem/BioNeMo、靶点和扰动数据，分别验证性质、靶点作用、风险及功能结局，避免把一个代理分数当作延寿效果。
3. **建立真实实验反馈**：与合格研究团队合作，把独立复现、功能/生存结果和不良事件回写；明确失败和停止条件。只有外部证据改善，才可能支持“干预越来越好”。

已有项目比较见 [EXISTING_PROJECTS.md](docs/EXISTING_PROJECTS.md)。所有候选均未在本库中建立人体延寿结论；不提供给个人使用的治疗或剂量方案。

## 目录

`longevity/` 后端、检索、数据适配及优化器；`web/` 无构建前端；`data/` 策展种子；`tests/` 行为测试；`integrations/` OpenEvolve 扩展；`docs/` 科学边界、来源及迭代记录；`runtime/` 本机研究数据与报告。

## 归属

DrugAge/HAGR 数据遵循 [CC BY 3.0 及原站要求](https://genomics.senescence.info/legal.html)，来源和参考论文保存在快照中。OpenEvolve 为 Apache-2.0，已检查提交 `04a37f191b2eb367daef455057a0470c0ac853d8`。本项目默认引擎为独立实现，未声称运行了上游的全部功能。

## 已执行的历史实验

两次运行共 144 代，评估了 576 个排序策略提案，22 次策略晋升。实验评分反映与预定义研究排序准则的一致性，不能解释为发现了 22 种延寿干预。[首轮导出](results/first-experiment.json) · [两轮完整导出](results/research-report.json) · [历史发布记录](results/historical-release-manifest.json)

[DrugAge 归档快照](results/drugage.json) 保留当时的来源、版本、署名和哈希。在本目录运行以下命令可加载该版本到工作台。

```powershell
New-Item -ItemType Directory -Force runtime | Out-Null
Copy-Item results/drugage.json runtime/drugage.json
```
