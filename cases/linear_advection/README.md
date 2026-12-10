# FL01 · 周期线性对流

`run_fluidlab('linear_advection')` 求解单位周期区间的 `q_t+a q_x=0`。默认 `a=1`，初值为正弦单元均值。设置 `cfg.experiment.profile='square'` 可用方波均值，对照精确平移。输出 `L2`、`Linf`、过冲、欠冲和质量变化。`benchmark_advection()` 比较迎风、MUSCL 和 WENO5，统一使用 SSPRK3。间断附近的误差包含通量耗散与重构误差。
