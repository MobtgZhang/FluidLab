# 开发指南

`cases/fluidlab_case.m` 是注册表。每个 `case_<id>.m` 处理 `configure`、`initialize`、`analyze`，带解析参考的算例增加 `exact`，1D 显式模型实现 `rhs`。在 `tests/integration/test_experiments.m` 中复用注册表做全库短时检查。

每个新边界需要先确定法向速度、切向 ghost、压力边界和修正后的出口通量。一起更新速度约束与 `D G` 边界，使用包含长方形网格和随机场的算子测试复核。

Octave 是唯一的数值依赖。研究试验使用独立配置和 `results/` 路径。提交基准表时使用相同残差目标、网格、线程环境和 RHS，记录收敛失败行。Ubuntu 26.04 容器 CI 记录镜像摘要和 Octave 包版本。
