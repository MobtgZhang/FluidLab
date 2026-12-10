# FL03 · Burgers' Equation

`run_fluidlab('burgers_equation')` solves `q_t+(q²/2)_x=nu q_xx` on the unit periodic interval. It combines a local Lax–Friedrichs flux with a centered viscous term. The initial condition and reference solution are constructed from sine and cosine heat modes using the Cole–Hopf formula; cell averages are then obtained from face differences of the logarithmic potential. The case reports smooth-solution error and conservation diagnostics.

Set `cfg.experiment.profile='riemann'` to solve the inviscid problem. The initial condition is 1 on the middle half of the interval and 0 in the remaining cells. Before the waves interact, compare against the analytical rarefaction and shock solution, and compare the measured speed of the right-moving shock with the Rankine–Hugoniot speed of 0.5.
