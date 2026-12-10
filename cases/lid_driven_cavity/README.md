# FL06 · Lid-Driven Cavity

`run_fluidlab('lid_driven_cavity')` starts from rest in a square cavity whose top-wall tangential velocity is 1. Normal velocity is zero on all walls, with the corner normal constraint taking precedence. `benchmark_cavity(48,100,35)` compares against the original coordinates in Ghia Tables I and II and computes RMS errors along the velocity centerlines and the steady-state residual. Re 400 and 1000 and longer end times are available. At higher Re, verify grid resolution and steady-state metrics.
