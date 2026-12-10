function dt = adaptive_timestep(state, grid, cfg, target)
  speed = max(abs(state.U(:)))/grid.dx + max(abs(state.V(:)))/grid.dy;
  diffusivity = max(cfg.physics.nu,cfg.physics.kappa);
  rate = speed + 2*diffusivity*(grid.dx^-2+grid.dy^-2);
  dt = min([cfg.time.CFL/rate, cfg.time.dtMax, target-state.t]);
  if ~isfinite(dt) || dt <= 0 || state.t+dt <= state.t
    error('FluidLab:timestep','Cannot advance at t=%.12g (dt=%.12g)', state.t,dt);
  end
end
