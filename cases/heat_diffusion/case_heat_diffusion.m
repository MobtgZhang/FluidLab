function value = case_heat_diffusion(action,cfg,grid,state,time)
  switch action
    case 'configure'
      cfg.solver.backend = 'scalar1d';
      cfg.grid.Nx = 40;
      cfg.grid.Ny = 4;
      cfg.physics.kappa = 0.03;
      value = cfg;
    case 'initialize'
      value = state;
      value.scalar = exact(cfg,grid,0);
    case 'rhs'
      value = cfg.physics.kappa*(circshift(state,1,2)-2*state+circshift(state,-1,2))/grid.dx^2;
    case 'exact'
      value = exact(cfg,grid,state);
    case 'analyze'
      result = cfg;
      value = convergence_metrics(result.final_state.scalar,exact(result.config,result.grid,result.final_state.t));
      value.amplitude_ratio = norm(result.final_state.scalar)/norm(result.snapshots(1).scalar);
  end
end

function field = exact(cfg,grid,time)
  wave = 2*pi/grid.Lx;
  field = sin(wave*grid.xc)*exp(-cfg.physics.kappa*wave^2*time);
end
