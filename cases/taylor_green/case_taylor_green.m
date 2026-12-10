function value = case_taylor_green(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.grid.Lx = 2*pi;
      cfg.grid.Ly = 2*pi;
      cfg.physics.Re = 10;
      cfg.solver.pressure = 'fft';
      cfg.time.tEnd = 1;
      cfg.time.outputInterval = 0.1;
      value = cfg;
    case 'initialize'
      value = state;
      reference = exact(cfg,grid,0);
      value.U = reference.U;
      value.V = reference.V;
      value.P = reference.P;
      if strcmp(cfg.solver.backend,'spectral')
        value = advance_vorticity(value,grid,cfg,0,reference.omega);
      end
    case 'exact'
      value = exact(cfg,grid,state);
    case 'analyze'
      result = cfg;
      state = result.final_state;
      grid = result.grid;
      reference = exact(result.config,grid,state.t);
      value = convergence_metrics([state.U(:,1:end-1)(:);state.V(1:end-1,:)(:)], ...
                                  [reference.U(:,1:end-1)(:);reference.V(1:end-1,:)(:)]);
      value.vorticity = convergence_metrics(compute_vorticity(state,grid,result.config),reference.omega);
      value.energy_ratio = result.history(end,4)/result.history(1,4);
      value.exact_energy_ratio = exp(-4*result.config.physics.nu*state.t);
      value.energy_relative_error = abs(value.energy_ratio/value.exact_energy_ratio-1);
      if strcmp(result.config.solver.backend,'mac')
        value.pressure = convergence_metrics(state.P,reference.P);
      end
  end
end

function values = exact(cfg,grid,time)
  wave = 2*pi/grid.Lx;
  amplitude = exp(-2*cfg.physics.nu*wave^2*time);
  values.U = amplitude*cos(wave*grid.yc')*sin(wave*grid.xf);
  values.V = -amplitude*sin(wave*grid.yf')*cos(wave*grid.xc);
  values.P = amplitude^2*(cos(2*wave*grid.yc')+cos(2*wave*grid.xc))/4;
  values.omega = 2*wave*amplitude*sin(wave*grid.yc')*sin(wave*grid.xc);
end
