function value = case_heat_diffusion(action,cfg,grid,state,time)
  switch action
    case 'configure'
      cfg.solver.backend = 'scalar1d';
      cfg.grid.Nx = 40;
      cfg.grid.Ny = 4;
      cfg.physics.kappa = 0.03;
      cfg.experiment.profile = 'sine';
      value = cfg;
    case 'initialize'
      value = state;
      value.scalar = exact(cfg,grid,0);
    case 'rhs'
      value = cfg.physics.kappa*(circshift(state,1,2)-2*state+circshift(state,-1,2))/grid.dx^2;
    case 'exact'
      value = exact(cfg,grid,state);
    case 'analyze'
      result = cfg;
      value = convergence_metrics(result.final_state.scalar,exact(result.config,result.grid,result.final_state.t));
      value.amplitude_ratio = norm(result.final_state.scalar)/norm(result.snapshots(1).scalar);
  end
end

function field = exact(cfg,grid,time)
  if strcmp(cfg.experiment.profile,'sine')
    modes = 1;
    amplitudes = 1;
  elseif strcmp(cfg.experiment.profile,'multi_mode')
    modes = [1,3,5];
    amplitudes = [1,0.35,0.15];
  else
    error('FluidLab:heat','Choose sine or multi_mode profile');
  end
  field = zeros(1,grid.Nx);
  for index = 1:numel(modes)
    wave = 2*pi*modes(index)/grid.Lx;
    cellAverage = sin(wave*grid.dx/2)/(wave*grid.dx/2);
    field = field + amplitudes(index)*cellAverage*sin(wave*grid.xc) ...
            *exp(-cfg.physics.kappa*wave^2*time);
  end
end
