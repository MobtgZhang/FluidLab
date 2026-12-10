# 实验目录

通过 `run_fluidlab('<id>')` 运行任一算例。默认设置用于较低成本的演示。高分辨率结论应使用网格、时间步和压力容差的敏感性分析。

| 编号 | 算例 | 输出或验证 |
|---|---|---|
| FL01 | [linear_advection](../../cases/linear_advection/README.md) | 精确平移、质量、过冲 |
| FL02 | [heat_diffusion](../../cases/heat_diffusion/README.md) | 正弦衰减、时空阶 |
| FL03 | [burgers_equation](../../cases/burgers_equation/README.md) | Cole–Hopf 解析解 |
| FL04 | [poiseuille_flow](../../cases/poiseuille_flow/README.md) | 抛物线、流量、剪切 |
| FL05 | [taylor_green](../../cases/taylor_green/README.md) | 速度、压力、涡量、能量 |
| FL06 | [lid_driven_cavity](../../cases/lid_driven_cavity/README.md) | Ghia 两条中心线与稳态残差 |
| FL07 | [cylinder_wake](../../cases/cylinder_wake/README.md) | 定性尾迹和格点应力估计 |
| FL08 | [double_shear_layer](../../cases/double_shear_layer/README.md) | 横向扰动与涡量演化 |
| FL09 | [vortex_merging](../../cases/vortex_merging/README.md) | 零均值涡量与涡对相互作用 |
| FL10 | [smoke_transport](../../cases/smoke_transport/README.md) | 染料质量、平流扩散和粒子 |
| FL11 | [rayleigh_benard](../../cases/rayleigh_benard/README.md) | 导热态与三种 Nu 估计 |
| FL12 | [decaying_turbulence](../../cases/decaying_turbulence/README.md) | 去混叠能谱及高波数占比 |
