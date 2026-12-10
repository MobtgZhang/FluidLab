# FL05 · Taylor–Green Vortex

`run_fluidlab('taylor_green')` samples analytical MAC face velocities on the periodic domain `[0,2π]²`; defaults are `nu=0.1` and `tEnd=1`. Compare velocity, pressure, vorticity, and `E(t)/E(0)=exp(-4*nu*t)`. `make verify` measures the energy deviation using a `128²` grid, MUSCL, and RK2. Set `backend` to `spectral` and use `ssprk3` to compare the spectral vorticity solution. The spectral backend provides reference comparisons for velocity and vorticity only.
