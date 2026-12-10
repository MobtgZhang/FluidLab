function value = case_poiseuille_flow(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.boundary.y = 'wall';
      cfg.grid.Lx = 2;
      cfg.physics.force = [0.08,0];
      value = cfg;
    case 'initialize'
      value = state;
      value.U = repmat(profile(cfg,grid),1,grid.Nx+1);
    case 'exact'
      value = profile(cfg,grid);
    case 'analyze'
      result = cfg;
      grid = result.grid;
      cfg = result.config;
      numerical = mean(result.final_state.U(:,1:grid.Nx),2);
      value = convergence_metrics(numerical,profile(cfg,grid));
      value.flow_rate = sum(numerical)*grid.dy;
      value.exact_flow_rate = cfg.physics.force(1)*grid.Ly^3/(12*cfg.physics.nu);
      value.wall_shear = 2*cfg.physics.nu*[numerical(1),numerical(end)]/grid.dy;
      [rhsU,rhsV] = momentum_rhs(result.final_state,grid,cfg);
      value.steady_rhs_max = max(abs([rhsU(:);rhsV(:)]));
  end
end

function velocity = profile(cfg,grid)
  velocity = (cfg.physics.force(1)/(2*cfg.physics.nu))*grid.yc'.*(grid.Ly-grid.yc');
end
