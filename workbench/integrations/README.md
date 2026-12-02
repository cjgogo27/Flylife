# OpenEvolve 兼容扩展

本扩展针对上游 [OpenEvolve](https://github.com/algorithmicsuperintelligence/openevolve) 的 `evaluate(program_path)` 接口开发。检查的上游提交：`04a37f191b2eb367daef455057a0470c0ac853d8`（Apache-2.0）。当前本地检出了上游源码到 `vendor/openevolve`，该目录不纳入本项目源码包。

默认工作台使用本项目的可复现数值进化器，不需要 LLM。下面的模型驱动模式是可选扩展，**尚未调用模型执行**，需要自行配置可用模型。

```powershell
python integrations/openevolve_evaluator.py integrations/initial_policy.py
# 如果使用的是源码压缩包，先取得上游：
git clone https://github.com/algorithmicsuperintelligence/openevolve.git vendor/openevolve
git -C vendor/openevolve checkout 04a37f191b2eb367daef455057a0470c0ac853d8
python -m venv .venv
.venv/Scripts/python -m pip install -e vendor/openevolve
# 在 openevolve_config.yaml 中填写已有本地模型的名称，或配置自己的兼容服务。
.venv/Scripts/python vendor/openevolve/openevolve-run.py integrations/initial_policy.py integrations/openevolve_evaluator.py --config integrations/openevolve_config.yaml --iterations 40
```

`POLICY` 是候选的唯一内容。评估器只用 Python AST 读取字面量，不导入或执行模型写出的程序。固定证据规则、风险惩罚方向、基准和保留集不会进入可变区域。评估器只输出训练/开发集指标，不访问保留集，也不会自动晋升外部策略至工作台。

这项扩展优化的仍是研究排序，不是分子性质模型或延寿药效。下一阶段应接入专家盲评和独立实验数据，把真实外部验证作为策略晋升依据。
