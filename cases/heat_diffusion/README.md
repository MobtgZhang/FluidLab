# FL02 · 周期热扩散

`run_fluidlab('heat_diffusion')` 用周期中心差分推进 `q_t=kappa q_xx`。默认单位区间、`kappa=0.03`，参考解为以 `exp(-kappa*(2*pi)^2*t)` 衰减的正弦。可选 `cfg.solver.integrator='cn'`。验证脚本对照连续解测空间误差，对照差分 Fourier 模态测时间误差。
