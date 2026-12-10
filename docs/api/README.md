# Octave API

在项目根目录调用 `startup;`。`fluidlab_case()` 列出算例，`fluidlab_case(name)` 返回基础配置。可以直接设置 `cfg.grid`、`cfg.physics`、`cfg.time`、`cfg.solver`、`cfg.io`、`cfg.seed`。`validate_config` 检查组合并根据 `Re` 或 `Pr`/`Ra` 写入派生系数。

```octave
cfg = fluidlab_case('smoke_transport');
partial = run_simulation(cfg, [], @(state, row) state.step < 10);
save_checkpoint('results/smoke_partial.mat', partial);
result = run_simulation(cfg, load_checkpoint('results/smoke_partial.mat'));
directory = export_results(result);
```

`observer(state,row)` 在初值及每个已接受时间步调用，返回 `false` 停止。恢复使用相同的验证后配置，保留绝对物理输出时间。`result.history_columns` 对应 `history` 矩阵列。`snapshots` 在输出时刻保留，到达上限时保留初始帧并舍弃最老的后续帧。`final_state` 始终是最后一个已接受状态。

| 变量 | 数组 shape | 坐标 |
|---|---|---|
| `P`, 2D `scalar` | `Ny × Nx` | `yc`, `xc` |
| `U` | `Ny × (Nx+1)` | `yc`, `xf` |
| `V` | `(Ny+1) × Nx` | `yf`, `xc` |
| `particles` | `count × 2` | `[x, y]` |
| 1D `scalar` | `1 × Nx` | `xc` |

`gradient_operator` 返回两个交错分量。`build_poisson_matrix` 构造 `ops.A`、`ops.reduced` 和 `ops.bc.free`。`projection_step` 返回修正后的状态和实际残差、迭代次数、残差历史、壁钟时间及均值处理量。

`compute_pod(X,weights,rank,center)` 接收自由度 × 时间矩阵，权重为每个自由度的体积。拼接周期 MAC 速度时各自删除最后一个重复面。`compute_dmd(X,dt,rank)` 要求等间隔时间采样，使用 `reconstruct_modes(model,times)` 给出采样格点上的重建。拟合后应留出若干时间样本检查重建误差。
