function value = case_rayleigh_benard(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.boundary.y = 'wall';
      cfg.boundary.temperature = [1,0];
      cfg.grid = struct('Nx',32,'Ny',16,'Lx',2,'Ly',1);
      cfg.solver.advection = 'muscl';
      cfg.solver.scalar = 'muscl';
      cfg.solver.integrator = 'rk2';
      cfg.time.tEnd = 0.08;
      cfg.time.outputInterval = 0.02;
      cfg.experiment.perturbation = 0.01;
      value = cfg;
    case 'initialize'
      value = state;
      [posX,posY] = meshgrid(grid.xc/grid.Lx,grid.yc/grid.Ly);
      value.scalar = 1-posY+cfg.experiment.perturbation*sin(2*pi*posX).*sin(pi*posY);
    case 'analyze'
      value.nusselt = cfg.history(end,14:16);
  end
end
