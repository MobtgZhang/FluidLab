function value = case_lid_driven_cavity(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.boundary.x = 'wall';
      cfg.boundary.y = 'wall';
      cfg.boundary.lidSpeed = 1;
      cfg.solver.advection = 'muscl';
      cfg.solver.integrator = 'rk2';
      value = cfg;
    case 'initialize'
      value = state;
    case 'analyze'
      result = cfg;
      grid = result.grid;
      state = result.final_state;
      value.y = [0,grid.yc,grid.Ly];
      value.x = [0,grid.xc,grid.Lx];
      value.u_centerline = [0;interp1(grid.xf,state.U.',grid.Lx/2).';result.config.boundary.lidSpeed];
      value.v_centerline = [0,interp1(grid.yf,state.V,grid.Ly/2),0];
      [rhsU,rhsV] = momentum_rhs(state,grid,result.config);
      [gradU,gradV] = gradient_operator(state.P,grid);
      value.steady_rhs_max = max(abs([rhsU(:,2:end-1)(:)-gradU(:,2:end-1)(:); ...
                                    rhsV(2:end-1,:)(:)-gradV(2:end-1,:)(:)]));
  end
end
