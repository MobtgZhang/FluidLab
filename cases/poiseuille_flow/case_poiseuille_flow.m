function value = case_poiseuille_flow(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.boundary.y = 'wall';
      cfg.grid.Lx = 2;
      cfg.physics.force = [0.08,0];
      cfg.experiment.initial = 'steady';
      value = cfg;
    case 'initialize'
      value = state;
      if strcmp(cfg.experiment.initial,'steady')
        value.U = repmat(profile(cfg,grid,Inf),1,grid.Nx+1);
      elseif strcmp(cfg.experiment.initial,'rest')
        value.U(:) = 0;
      else
        error('FluidLab:poiseuille','Choose steady or rest initial condition');
      end
    case 'exact'
      value = profile(cfg,grid,state);
    case 'analyze'
      result = cfg;
      grid = result.grid;
      cfg = result.config;
      numerical = mean(result.final_state.U(:,1:grid.Nx),2);
      value = convergence_metrics(numerical,profile(cfg,grid,result.final_state.t));
      value.flow_rate = sum(numerical)*grid.dy;
      value.exact_flow_rate = exact_flow_rate(cfg,grid,result.final_state.t);
      value.wall_shear = 2*cfg.physics.nu*[numerical(1),numerical(end)]/grid.dy;
      [rhsU,rhsV] = momentum_rhs(result.final_state,grid,cfg);
      value.steady_rhs_max = max(abs([rhsU(:);rhsV(:)]));
  end
end

function velocity = profile(cfg,grid,time)
  if isinf(time)
    velocity = (cfg.physics.force(1)/(2*cfg.physics.nu))*grid.yc'.*(grid.Ly-grid.yc');
    return;
  end
  if strcmp(cfg.experiment.initial,'steady')
    velocity = profile(cfg,grid,Inf);
    return;
  end
  height = grid.Ly;
  force = cfg.physics.force(1);
  viscosity = cfg.physics.nu;
  velocity = profile(cfg,grid,Inf);
  for mode = 1:2:81
    decay = exp(-viscosity*(mode*pi/height)^2*time);
    velocity = velocity - 4*force*height^2/(viscosity*pi^3*mode^3) ...
                *sin(mode*pi*grid.yc'/height)*decay;
  end
end

function flow = exact_flow_rate(cfg,grid,time)
  flow = cfg.physics.force(1)*grid.Ly^3/(12*cfg.physics.nu);
  if strcmp(cfg.experiment.initial,'rest')
    transient = 0;
    for mode = 1:2:81
      transient = transient + exp(-cfg.physics.nu*(mode*pi/grid.Ly)^2*time)/mode^4;
    end
    flow = flow - 8*cfg.physics.force(1)*grid.Ly^3 ...
           /(cfg.physics.nu*pi^4)*transient;
  end
end
