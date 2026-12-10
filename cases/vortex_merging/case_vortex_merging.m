function value = case_vortex_merging(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.physics.Re = 5000;
      cfg.solver.pressure = 'fft';
      cfg.solver.advection = 'muscl';
      cfg.solver.integrator = 'rk2';
      cfg.time.tEnd = 1;
      value = cfg;
    case 'initialize'
      value = state;
      [posX,posY] = meshgrid(grid.xf(1:end-1)/grid.Lx,grid.yf(1:end-1)/grid.Ly);
      periodicDistance = @(position,center) mod(position-center+0.5,1)-0.5;
      radius1 = hypot(periodicDistance(posX,0.38),periodicDistance(posY,0.5));
      radius2 = hypot(periodicDistance(posX,0.62),periodicDistance(posY,0.5));
      omega = 20*(exp(-(radius1/0.08).^2)+exp(-(radius2/0.08).^2));
      stream = solve_fft(omega-mean(omega(:)),grid);
      stream = stream([1:end,1],[1:end,1]);
      value.U = diff(stream,1,1)/grid.dy;
      value.V = -diff(stream,1,2)/grid.dx;
    case 'analyze'
      result = cfg;
      omega = compute_vorticity(result.final_state,result.grid,result.config);
      value.circulation = sum(omega(:))*result.grid.dx*result.grid.dy;
      value.peak_vorticity = max(omega(:));
  end
end
