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
      cfg.experiment.horizontal_mode = 1;
      cfg.experiment.secondary_mode = 0;
      value = cfg;
    case 'initialize'
      value = state;
      [posX,posY] = meshgrid(grid.xc/grid.Lx,grid.yc/grid.Ly);
      primary = sin(2*pi*cfg.experiment.horizontal_mode*posX).*sin(pi*posY);
      secondary = sin(2*pi*cfg.experiment.secondary_mode*posX).*sin(2*pi*posY);
      value.scalar = 1-posY+cfg.experiment.perturbation*(primary+0.25*secondary);
    case 'analyze'
      result = cfg;
      value.nusselt = result.history(end,14:16);
      value.nusselt_disagreement = max(value.nusselt)-min(value.nusselt);
      centerU = (result.final_state.U(:,1:end-1)+result.final_state.U(:,2:end))/2;
      centerV = (result.final_state.V(1:end-1,:)+result.final_state.V(2:end,:))/2;
      value.max_speed = max(hypot(centerU(:),centerV(:)));
      [posX,posY] = meshgrid(result.grid.xc/result.grid.Lx,result.grid.yc/result.grid.Ly);
      conductive = 1-posY;
      value.temperature_departure = sqrt(mean((result.final_state.scalar(:)-conductive(:)).^2));
  end
end
