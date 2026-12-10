# FluidLab

以 GNU Octave 编写的二维计算流体力学实验室。源码覆盖 MAC 交错网格、压力投影、标量输运、周期涡量谱方法、诊断、科学图像和可选桌面工作台。

运行 `make gallery` 可在本地生成 Taylor–Green 涡旋的解析对照、能量及网格收敛图 `gallery/scientific_figures/taylor_green.png`。模拟使用 `64 × 64` 周期网格、`Re=10`、MUSCL、RK2 和离散 FFT 压力求解。收敛面板来自单独的 `16² / 32² / 64²` 运行。配置、诊断及快照写入 `results/gallery/`。

## 快速开始

```sh
sudo apt install octave make git
make doctor test demo
make verify
```

无需 Octave Forge 包。基线为 Ubuntu 26.04 和 GNU Octave 11.1。`make demo` 默认运行 Taylor–Green 并输出唯一的 `results/taylor_green/<run-id>/` 目录。每次运行保存配置、诊断、检查点、快照和环境记录。

```octave
startup;
disp(fluidlab_case());
cfg = fluidlab_case('taylor_green');
cfg.grid.Nx = 64;
cfg.grid.Ny = 64;
cfg.solver.advection = 'muscl';
cfg.solver.integrator = 'rk2';
result = run_fluidlab(cfg);
```

| 命令 | 输出 |
|---|---|
| `make test` | 网格、算子、求解器、输运格式、12 个算例冒烟、检查点与回归 |
| `make verify` | 解析误差、收敛阶、阶段性验收表和 128² Taylor–Green 能量结果 |
| `make benchmark` | 7 种 Poisson 算法、输运格式、方腔、定性圆柱和网格收敛 |
| `make gallery` | PNG 科学图、动画帧和配套的数值数据 |
| `make studio` | Qt 工作台，支持运行、暂停、继续、单步、停止、重置与导出 |

图集需要可用的 Qt 显示环境或 `gnuplot-nox ghostscript`。动画帧可选用 FFmpeg 编码。Studio 需要 Octave 的 Qt 工具包，可用 `xvfb-run -a octave --no-gui` 进行自动化图形测试。

## 实现与验证状态

| 状态 | 内容 |
|---|---|
| Verified | 离散梯度/散度/Poisson 一致性、周期压力投影、FL01–03 解析对照、Taylor–Green、周期染料守恒、导热态和检查点恢复 |
| Implemented | 壁面与入口/出口、7 种压力求解器、5 种输运方法、Euler 增量压力校正、谱后端、POD/DMD、粒子、LIC、Studio 和 12 个算例 |
| Experimental | 阶梯圆柱及阻升力估算、有限时间热对流、双剪切层与二维衰减实验 |
| Planned | DFG 2D-2 定量验证、精细浸没边界、耦合压力的高阶时间验证 |

周期正弦 MUSCL 实测 RMS 收敛阶为 1.7544，光滑单调区域的半离散通量实测为 1.9527。适用条件和实测误差见[验证记录](docs/verification/README.md)。

[理论](docs/theory/README.md) · [数值方法](docs/numerical_methods/README.md) · [算例](docs/experiments/README.md) · [API](docs/api/README.md) · [图集](gallery/scientific_figures/README.md) · [贡献](CONTRIBUTING.md) · [引用](CITATION.cff) · [MIT 许可](LICENSE)
