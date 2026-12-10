function value = case_burgers_equation(action,cfg,grid,state,time)
  switch action
    case 'configure'
      cfg.solver.backend = 'scalar1d';
      cfg.grid.Nx = 64;
      cfg.grid.Ny = 4;
      cfg.physics.Re = 30;
      cfg.experiment.profile = 'cole_hopf';
      value = cfg;
    case 'initialize'
      value = state;
      value.scalar = exact(cfg,grid,0);
    case 'rhs'
      right = circshift(state,-1,2);
      flux = (state.^2+right.^2)/4 - max(abs(state),abs(right)).*(right-state)/2;
      value = (circshift(flux,1,2)-flux)/grid.dx + ...
              cfg.physics.nu*(circshift(state,1,2)-2*state+right)/grid.dx^2;
    case 'exact'
      value = exact(cfg,grid,state);
    case 'analyze'
      result = cfg;
      value = convergence_metrics(result.final_state.scalar,exact(result.config,result.grid,result.final_state.t));
      if strcmp(result.config.experiment.profile,'riemann')
        centers = result.grid.xc;
        values = result.final_state.scalar;
        crossing = find(values(1:end-1)>=1/2 & values(2:end)<1/2,1,'last');
        value.shock_speed_reference = 1/2;
        value.shock_speed_measured = NaN;
        if ~isempty(crossing) && result.final_state.t>0
          fraction = (values(crossing)-1/2)/(values(crossing)-values(crossing+1));
          location = centers(crossing)+fraction*result.grid.dx;
          value.shock_speed_measured = (location-3*result.grid.Lx/4)/result.final_state.t;
        end
      end
  end
end

function field = exact(cfg,grid,time)
  if strcmp(cfg.experiment.profile,'riemann')
    offset = grid.xf-grid.Lx/4;
    shock = grid.Lx/2+time/2;
    if time == 0, volume = min(max(offset,0),shock);
    else
      ramp = min(max(offset,0),time);
      volume = ramp.^2/(2*time)+min(max(offset-time,0),shock-time);
    end
    field = diff(volume)/grid.dx;
    return;
  end
  wave = 2*pi/grid.Lx;
  amplitude = 0.4*exp(-cfg.physics.nu*wave^2*time);
  potential = 1+amplitude*cos(wave*grid.xf);
  field = -2*cfg.physics.nu*diff(log(potential))/grid.dx;
end
