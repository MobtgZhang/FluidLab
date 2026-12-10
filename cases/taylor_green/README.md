# FL05 · Taylor–Green 涡旋

`run_fluidlab('taylor_green')` 在 `[0,2π]²` 周期域采样解析 MAC 面速度，默认 `nu=0.1`、`tEnd=1`。对照速度、压力、涡量及 `E(t)/E(0)=exp(-4*nu*t)`。`make verify` 采用 `128²`、MUSCL 和 RK2 测能量偏差。将 `backend` 设为 `spectral` 并使用 `ssprk3` 可比较谱涡量。谱后端只输出速度和涡量的参考对照。
