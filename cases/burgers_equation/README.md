# FL03 · Burgers 方程

`run_fluidlab('burgers_equation')` 求解单位周期区间的 `q_t+(q²/2)_x=nu q_xx`。局部 Lax–Friedrichs 通量与中心黏性项组合。初值及参考解由 Cole–Hopf 公式从正余弦热模态构造，再用对数势的面差得到单元均值。输出光滑解误差与守恒诊断。

设置 `cfg.experiment.profile='riemann'` 求解无黏问题。初值在区间中间一半取 1，在其余单元取 0。用相遇前的稀疏波与激波解析解作参考，并将右侧激波的数值速度与 Rankine–Hugoniot 速度 0.5 对照。
