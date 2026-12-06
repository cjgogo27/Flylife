# Flylife

Flylife 记录一组围绕正常衰老的计算研究。仓库保留了年龄预测模型的复现、已发表寿命数据的复核、西罗莫司衍生物的结构设计，以及根据上一轮结果自动选样的代码和账本。新设计分子目前只完成了计算评估，尚无本项目产生的细胞、动物或人体药效数据。

## 2026-12-06 更新

复算了 NIA ITP 的 17 个自然衰老小鼠队列、36,973 只小鼠的生存记录。同一雷帕霉素方案在两批雌鼠中重复得到生存收益。扩大到 35 项同期用药方案比较，C2011 雌鼠的二甲双胍＋雷帕霉素优于二甲双胍单药，该队列缺少雷帕霉素单药组。[延寿验证、分性别结果与可复算代码](experiments/mouse-lifespan-replication/README.md)

## 2026-12-03 更新

在两项已发表的线虫研究中比较了 Thompson 采样、EXP3、贪心与随机选样，并在发现池中直接评估两步规划。结构分支新增 15 对西罗莫司侧链立体异构体，比较了封端片段与完整母体构象。[强化学习选药实验与完整轨迹](experiments/rsi-loop/policy-search/README.md) · [新分子与几何复验](experiments/rsi-loop/geometry/expanded-search/README.md)

## 从哪里读起

| 研究问题 | 主要材料 |
| --- | --- |
| 能否重建 SRSF1 研究使用的转录组年龄模型？ | [Clock 复现与运行说明](clock-reproduction/README.md) · [年龄预测误差和逐样本核对](clock-reproduction/results/clock_results_zh.md) |
| 早期两轮分子改动改善了什么？哪些动物结果来自既有药物？ | [两轮结构迭代和实验数据验证](experiments/抗衰老药物迭代与验证.md) · [第三轮结构与生存研究](experiments/round3/第三轮药物探索与统计验证.md) |
| GPT 根据前轮反馈选药，实际能否超过随机策略？ | [六轮飞轮实验](experiments/rsi-loop/README.md) · [24 次主动选样的收益](experiments/rsi-loop/external/acquisition/选样收益.md) · [另一实验室的寿命数据验证](experiments/rsi-loop/external/独立线虫寿命验证.md) |
| 实际生成了哪些分子？ | [第一批完整结构 SDF](experiments/rsi-loop/geometry/structures.sdf) · [第二批完整结构 SDF](experiments/rsi-loop/geometry/extension/results/structures.sdf) · [第二批几何复验](experiments/rsi-loop/geometry/extension/README.md) |
| 真实实验结果如何进入下一轮？ | [工作单、数据格式与回传规则](experiments/rsi-loop/LIVE.md) · [新分子验证和训练决策](experiments/rsi-loop/验证与训练.md) |
| 最早的研究优先级工作台如何运行？ | [工作台、公开数据与历史运行](workbench/README.md) |

## 已经得到的结果

- **Clock 复现。** 在作者图 1c 所用的队列上，重建模型的年龄预测平均绝对误差为训练集 3.29 年（306 个样本）、测试集 9.63 年（105 个样本），与源表一致。该指标衡量转录组年龄预测。[完整核验](clock-reproduction/results/clock_results_zh.md)
- **选药。** 在已发表的线虫数据中，GPT 从同一候选池主动选择的 24 个分子相对同期对照的中位寿命变化，按分子等权平均为 −2.50%。相同预算下均匀随机抽取的期望为 −2.08%。六轮均未达到预设的策略晋级条件。[选样结果与抽样参照](experiments/rsi-loop/external/acquisition/选样收益.md)
- **结构。** 飞轮的两批计算覆盖了预设的 8 对侧链设计，共 16 个项目内新增的立体异构体。各批最佳挑战者均未在完整分子复验中超过原四元环几何对照。药效、可制备性与体内寿命需要各自对应的实测证据。[首批计算](experiments/rsi-loop/geometry/README.md) · [第二批计算](experiments/rsi-loop/geometry/extension/README.md)

使用现成的提案和观察记录即可复核历史结果，无需再次发起大模型调用。不同实验的依赖、来源、下载方式和复现限制见对应目录。工作台的历史策略晋升属于研究优先级排序，不能与飞轮的选药结果或动物生存结局合并计数。

