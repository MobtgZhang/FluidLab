function value = case_linear_advection(action, cfg, grid, state, time)
  switch action
    case 'configure'
      cfg.solver.backend = 'scalar1d';
      cfg.grid.Nx = 64;
      cfg.grid.Ny = 4;
      cfg.experiment = struct('speed',1,'profile','sine');
      value = cfg;
    case 'initialize'
      value = state;
      value.scalar = exact(cfg,grid,0);
    case 'rhs'
      method = str2func(['advect_',cfg.solver.advection]);
      flux = method(state,cfg.experiment.speed*ones(1,grid.Nx+1),2,true);
      value = -diff(flux)/grid.dx;
    case 'exact'
      value = exact(cfg,grid,state);
    case 'analyze'
      result = cfg;
      reference = exact(result.config,result.grid,result.final_state.t);
      value = convergence_metrics(result.final_state.scalar,reference);
      value.undershoot = max(0,min(result.snapshots(1).scalar)-min(result.final_state.scalar));
      value.overshoot = max(0,max(result.final_state.scalar)-max(result.snapshots(1).scalar));
  end
end

function field = exact(cfg,grid,time)
  wave = 2*pi/grid.Lx;
  position = grid.xc-cfg.experiment.speed*time;
  switch cfg.experiment.profile
    case 'sine'
      field = sin(wave*position)*sin(wave*grid.dx/2)/(wave*grid.dx/2);
    case 'multi_wave'
      field = 0.65*sin(wave*position)*sin(wave*grid.dx/2)/(wave*grid.dx/2);
      second = 3*wave;
      field = field + 0.25*sin(second*position)*sin(second*grid.dx/2)/(second*grid.dx/2);
      field = field + 0.10*cos(5*wave*position)*sin(5*wave*grid.dx/2)/(5*wave*grid.dx/2);
    case 'square'
      left = position-grid.dx/2;
      right = position+grid.dx/2;
      field = (primitive(right,grid.Lx)-primitive(left,grid.Lx))/grid.dx;
    otherwise
      error('FluidLab:profile','Choose sine, multi_wave or square');
  end
end

function volume = primitive(position,length)
  period = floor(position/length);
  volume = period*length/2+min(max(position-period*length-length/4,0),length/2);
end
