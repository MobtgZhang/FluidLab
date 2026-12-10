function value = case_smoke_transport(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.solver.pressure = 'fft';
      cfg.solver.scalar = 'muscl';
      cfg.physics.kappa = 5e-4;
      cfg.particles = 80;
      cfg.time.tEnd = 0.5;
      value = cfg;
    case 'initialize'
      value = state;
      value.U = 0.8*ones(size(state.U));
      value.V = 0.2*ones(size(state.V));
      [posX,posY] = meshgrid(grid.xc/grid.Lx,grid.yc/grid.Ly);
      value.scalar = exp(-100*((posX-0.25).^2+(posY-0.45).^2));
    case 'analyze'
      result = cfg;
      value.relative_mass_change = result.history(end,11)/result.history(1,11)-1;
      value.peak_scalar = max(result.final_state.scalar(:));
  end
end
