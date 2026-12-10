function value = case_vortex_merging(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.physics.Re = 5000;
      cfg.solver.pressure = 'fft';
      cfg.solver.advection = 'muscl';
      cfg.solver.integrator = 'rk2';
      cfg.time.tEnd = 1;
      cfg.experiment.interaction = 'co_rotating';
      cfg.experiment.separation = 0.24;
      cfg.experiment.core_radius = 0.08;
      cfg.experiment.strength = 20;
      value = cfg;
    case 'initialize'
      value = state;
      [posX,posY] = meshgrid(grid.xf(1:end-1)/grid.Lx,grid.yf(1:end-1)/grid.Ly);
      periodicDistance = @(position,center) mod(position-center+0.5,1)-0.5;
      center1 = 0.5-cfg.experiment.separation/2;
      center2 = 0.5+cfg.experiment.separation/2;
      radius1 = hypot(periodicDistance(posX,center1),periodicDistance(posY,0.5));
      radius2 = hypot(periodicDistance(posX,center2),periodicDistance(posY,0.5));
      sign2 = 1;
      if strcmp(cfg.experiment.interaction,'dipole')
        sign2 = -1;
      elseif ~strcmp(cfg.experiment.interaction,'co_rotating')
        error('FluidLab:vortex','Choose co_rotating or dipole interaction');
      end
      omega = cfg.experiment.strength*(exp(-(radius1/cfg.experiment.core_radius).^2) ...
              +sign2*exp(-(radius2/cfg.experiment.core_radius).^2));
      stream = solve_fft(omega-mean(omega(:)),grid);
      stream = stream([1:end,1],[1:end,1]);
      value.U = diff(stream,1,1)/grid.dy;
      value.V = -diff(stream,1,2)/grid.dx;
    case 'analyze'
      result = cfg;
      omega = compute_vorticity(result.final_state,result.grid,result.config);
      value.circulation = sum(omega(:))*result.grid.dx*result.grid.dy;
      value.peak_vorticity = max(omega(:));
      value.positive_circulation = sum(max(omega(:),0))*result.grid.dx*result.grid.dy;
      value.negative_circulation = sum(min(omega(:),0))*result.grid.dx*result.grid.dy;
      value.kinetic_energy_ratio = result.history(end,4)/max(result.history(1,4),realmin);
      value.enstrophy_ratio = result.history(end,5)/max(result.history(1,5),realmin);
      value.divergence_max = max(result.history(:,7));
  end
end
