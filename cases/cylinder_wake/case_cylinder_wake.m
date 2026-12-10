function value = case_cylinder_wake(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.boundary.x = 'open';
      cfg.boundary.y = 'wall';
      cfg.grid = struct('Nx',80,'Ny',24,'Lx',4,'Ly',1);
      cfg.geometry.circle = [0.9,0.5,0.15];
      cfg.physics.Re = 400;
      cfg.time.tEnd = 1;
      value = cfg;
    case 'initialize'
      value = state;
      value.U = repmat(inflow(grid.yc,grid.Ly,cfg.boundary.inletSpeed),1,grid.Nx+1);
      value.V = 0.015*sin(pi*grid.yf'/grid.Ly)*exp(-((grid.xc-1.3)/0.25).^2);
    case 'analyze'
      result = cfg;
      value = drag_lift(result.final_state,result.grid,result.config);
      value.classification = 'qualitative staircase cylinder';
  end
end
