# FL04 · 平行板 Poiseuille 流

`run_fluidlab('poiseuille_flow')` 计算周期 x、静止无滑移 y 壁面的体力驱动流。初值为 `u=g*y*(H-y)/(2*nu)`、`v=0`，用已知剖面测试维持稳态的误差。报告流量与 `g*H³/(12*nu)` 对照、壁面剪切及未投影的动量 RHS。壁面剪切由相邻速度推算。
