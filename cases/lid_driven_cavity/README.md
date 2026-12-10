# FL06 · 顶盖驱动方腔

`run_fluidlab('lid_driven_cavity')` 从静止开始，方腔顶壁切向速度为 1，所有壁面法向速度为零，角点法向限制优先。`benchmark_cavity(48,100,35)` 对比 Ghia 表 I、II 的原坐标，并计算速度中心线 RMS 误差和稳态残差。可以选择 Re 400、1000 和更长的结束时间。高 Re 需复核网格和稳态指标。
