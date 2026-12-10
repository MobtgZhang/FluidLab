# Octave API

Run `startup;` from the project root. `fluidlab_case()` lists the available cases, and `fluidlab_case(name)` returns a base configuration. Configure a run by setting `cfg.grid`, `cfg.physics`, `cfg.time`, `cfg.solver`, `cfg.io`, or `cfg.seed`. `validate_config` checks parameter combinations and derives coefficients from `Re` or `Pr`/`Ra`.

```octave
cfg = fluidlab_case('smoke_transport');
partial = run_simulation(cfg, [], @(state, row) state.step < 10);
save_checkpoint('results/smoke_partial.mat', partial);
result = run_simulation(cfg, load_checkpoint('results/smoke_partial.mat'));
directory = export_results(result);
```

`observer(state,row)` is called for the initial state and after each accepted time step; return `false` to stop the run. Restart with the same validated configuration to preserve absolute physical output times. `result.history_columns` maps names to columns in the `history` matrix. `snapshots` are retained at output times; when the limit is reached, the initial frame is kept and the oldest later frame is discarded. `final_state` always contains the last accepted state.

| Variable | Array shape | Coordinates |
|---|---|---|
| `P`, 2D `scalar` | `Ny × Nx` | `yc`, `xc` |
| `U` | `Ny × (Nx+1)` | `yc`, `xf` |
| `V` | `(Ny+1) × Nx` | `yf`, `xc` |
| `particles` | `count × 2` | `[x, y]` |
| 1D `scalar` | `1 × Nx` | `xc` |

`gradient_operator` returns the two staggered components. `build_poisson_matrix` constructs `ops.A`, `ops.reduced`, and `ops.bc.free`. `projection_step` returns the corrected state, actual residual, iteration count, residual history, wall-clock time, and mean-treatment amount.

`compute_pod(X,weights,rank,center)` accepts a degrees-of-freedom-by-time matrix; each weight is the volume associated with one degree of freedom. When concatenating periodic MAC velocities, remove the final duplicated face from each component. `compute_dmd(X,dt,rank)` requires uniformly spaced snapshots. Use `reconstruct_modes(model,times)` to reconstruct at the sampled times. Hold out several time samples after fitting to evaluate reconstruction error.
