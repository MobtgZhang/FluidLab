function value = case_double_shear_layer(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.physics.Re = 1000;
      cfg.solver.pressure = 'fft';
      cfg.solver.advection = 'muscl';
      cfg.solver.integrator = 'rk2';
      cfg.time.tEnd = 1;
      cfg.experiment.shear_steepness = 8;
      cfg.experiment.perturbation = 0.04;
      cfg.experiment.perturbation_mode = 1;
      value = cfg;
    case 'initialize'
      value = state;
      value.U = repmat(tanh(cfg.experiment.shear_steepness* ...
                            cos(2*pi*grid.yc'/grid.Ly)),1,grid.Nx+1);
      value.V = repmat(cfg.experiment.perturbation* ...
                       sin(2*pi*cfg.experiment.perturbation_mode*grid.xc/grid.Lx),grid.Ny+1,1);
    case 'analyze'
      result = cfg;
      value.transverse_energy = sum(result.final_state.V(1:end-1,:)(:).^2)*result.grid.dx*result.grid.dy/2;
      value.initial_transverse_energy = sum(result.snapshots(1).V(1:end-1,:)(:).^2)*result.grid.dx*result.grid.dy/2;
      value.transverse_energy_amplification = value.transverse_energy/ ...
                                               max(value.initial_transverse_energy,realmin);
      value.kinetic_energy_ratio = result.history(end,4)/max(result.history(1,4),realmin);
      value.enstrophy_ratio = result.history(end,5)/max(result.history(1,5),realmin);
      value.divergence_max = max(result.history(:,7));
  end
end
