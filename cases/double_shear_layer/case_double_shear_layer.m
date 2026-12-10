function value = case_double_shear_layer(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.physics.Re = 1000;
      cfg.solver.pressure = 'fft';
      cfg.solver.advection = 'muscl';
      cfg.solver.integrator = 'rk2';
      cfg.time.tEnd = 1;
      value = cfg;
    case 'initialize'
      value = state;
      value.U = repmat(tanh(8*cos(2*pi*grid.yc'/grid.Ly)),1,grid.Nx+1);
      value.V = repmat(0.04*sin(2*pi*grid.xc/grid.Lx),grid.Ny+1,1);
    case 'analyze'
      result = cfg;
      value.transverse_energy = sum(result.final_state.V(1:end-1,:)(:).^2)*result.grid.dx*result.grid.dy/2;
      value.initial_transverse_energy = sum(result.snapshots(1).V(1:end-1,:)(:).^2)*result.grid.dx*result.grid.dy/2;
  end
end
