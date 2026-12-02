# 可复用项目与接入选择

检查日期：2026-10-24。以下能力和许可证来自项目官方仓库或数据库官方页面；实际接入状态以本项目代码和运行记录为准。此文档不声称已运行这些项目的全部模型。

| 项目 | 可复用部分 | 适合的位置 | 当前局限 |
| --- | --- | --- | --- |
| [LongeClaw](https://github.com/Insilico-org/longeclaw) | 长寿研究代理、PubMed、时钟/通路、DrugAge 工具 | 证据与模型适配器 | 时钟或 LLM 预测不等于临床延寿效果；需审查每个工具的指标含义 |
| [OpenEvolve](https://github.com/algorithmicsuperintelligence/openevolve) | 基于外部 evaluator 的进化搜索，候选存储和反馈 | 研究策略/代码的受约束优化 | 搜索只优化评估器；评估目标错误会放大偏差 |
| [DrugAge / HAGR](https://genomics.senescence.info/drugs/) | 模型生物药物干预和寿命记录 | 结构化证据导入 | 物种、性别、实验条件和重复论文需保留；不能当人体效应标签 |
| [DeepChem](https://github.com/deepchem/deepchem) | 分子特征、模型和药物发现数据工具 | 有可验证结构/实验数据后的分子预测层 | 分子预测、毒性代理终点与寿命之间仍需要实验桥接 |
| [BioNeMo Recipes](https://github.com/NVIDIA-BioNeMo/bionemo-recipes) | 生物与分子基础模型训练/适配方案 | 有计算资源时的专门模型工作器 | 需单独准备模型、GPU、数据与验证方案 |

推荐把系统组织成可替换适配器：证据库负责来源与结局；候选生成器负责可检验假设；固定评估器负责研究质量；优化器只能修改明确允许的策略；实验回写接口接收独立观测。这样可以接入现有工具，同时保持评价标准和审计记录可复核。

## 官方许可证与路径变更

- LongeClaw：仓库标识为 MIT，见 [LICENSE](https://github.com/Insilico-org/longeclaw/blob/main/LICENSE)。
- OpenEvolve：Apache-2.0；旧 `codelion/openevolve` 地址已重定向到 `algorithmicsuperintelligence/openevolve`，使用[当前仓库](https://github.com/algorithmicsuperintelligence/openevolve)固定版本。
- DrugAge/HAGR：官方[使用条款](https://genomics.senescence.info/legal.html)列出 CC BY 3.0，要求使用时署名；数据下载见[官方入口](https://genomics.senescence.info/download.html)。本原型种子来自逐篇核查的论文摘要性记录，并非 DrugAge 全量副本。
- DeepChem：仓库标识为 MIT，具体依赖和数据集另有各自许可。
- BioNeMo Recipes：当前仓库 [LICENSE/license.txt](https://github.com/NVIDIA-BioNeMo/bionemo-recipes/blob/main/LICENSE/license.txt)为 Apache-2.0；模型权重和数据的许可需要单独核查。旧 `NVIDIA/bionemo-framework` 页面已重定向到该项目。

## 接入前的可验收条件

1. 固定上游 commit 或 release，保留许可证与第三方归属。
2. 运行最小输入输出测试，明确缺少密钥、模型或 GPU 时的行为。
3. 对每个输出保存来源、时间、数据版本和模型版本。
4. 在独立数据上评价，并禁止用最终测试结果反复调参。
5. 将药物性质、动物生存、人类功能、替代标志物和真实人体寿命分别存储，避免聚成一个“延寿成功率”。

一小时的合理验收是研究软件的闭环能够运行、可以复现、知道自己依据什么以及何时拒绝更新。获得更有效的干预仍需要真实世界的独立实验反馈。

## 本原型已实现的 DrugAge 接入

`longevity/drugage.py` 提供标准库实现的下载、ZIP 内存解析、规范化、原子快照保存和本地查询。`scripts/sync_drugage.py` 可刷新官方数据。首个真实快照已保存至 `runtime/drugage.json`，来源和许可详见证据文档。它与 12 个人工核查的种子候选分别存储：前者是宽覆盖目录，后者提供更细的研究结论与限制注释；两者都不是临床结论。
