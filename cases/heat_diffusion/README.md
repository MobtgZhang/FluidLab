# FL02 · Periodic Heat Diffusion

`run_fluidlab('heat_diffusion')` advances `q_t=kappa q_xx` using periodic centered differences. The default single-sine profile provides a clear baseline. Set `cfg.experiment.profile='multi_mode'` to combine Fourier modes 1, 3, and 5; each mode decays at its own rate. The `cfg.solver.integrator='cn'` option is available. The analysis compares against the exact continuous modal solution, making this case useful for studying multi-scale decay, discrete dispersion error, and spatial/temporal convergence.
