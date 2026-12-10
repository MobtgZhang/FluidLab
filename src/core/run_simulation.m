function result = run_simulation(cfg, checkpoint, observer)
  if nargin < 2, checkpoint = []; end
  if nargin < 3, observer = []; end
  cfg = validate_config(cfg);
  grid = create_mac_grid(cfg.grid,cfg.boundary,cfg.geometry.circle);
  ops = [];
  if strcmp(cfg.solver.backend,'mac'), ops = build_poisson_matrix(grid,cfg.solver.pressure); end
  if isempty(checkpoint)
    state = initialize_state(cfg,grid);
    if strcmp(cfg.solver.backend,'mac')
      divergence = divergence_operator(state.U,state.V,grid);
      if max(abs(divergence(:))) > 100*eps*(1+max(abs(state.U(:)))/grid.dx+max(abs(state.V(:)))/grid.dy)
        initialPressure = state.P;
        state = projection_step(state,grid,ops,cfg,1);
        state.P = initialPressure;
      end
    end
    result = struct('config',cfg,'grid',grid,'final_state',state,'history',[], ...
                    'snapshots',state,'metadata',export_results(),'status','running');
    history = zeros(0,17);
    history(1,:) = diagnostics(state,grid,cfg,[]);
  else
    if ~isequaln(cfg,checkpoint.config)
      error('FluidLab:checkpoint','Resume requires the original validated configuration');
    end
    result = checkpoint;
    state = checkpoint.final_state;
    history = checkpoint.history;
  end
  snapshots = result.snapshots;
  result.status = 'running';
  proceed = isempty(observer) || observer(state,history(end,:));
  while state.t < cfg.time.tEnd && proceed
    if state.step >= cfg.time.maxSteps
      error('FluidLab:steps','Exceeded maxSteps at t=%.12g',state.t);
    end
    progress = state.t/cfg.time.outputInterval;
    nextOutput = (floor(progress+16*eps(progress))+1)*cfg.time.outputInterval;
    target = min(nextOutput,cfg.time.tEnd);
    dt = choose_step(state,grid,cfg,target);
    [state,stats] = advance_step(state,grid,ops,cfg,dt);
    if abs(state.t-target) <= 16*eps(target), state.t = target; end
    history(end+1,:) = diagnostics(state,grid,cfg,stats);
    if state.t == target
      if numel(snapshots) >= cfg.io.maxSnapshots, snapshots(2) = []; end
      snapshots(end+1) = state;
    end
    proceed = isempty(observer) || observer(state,history(end,:));
  end
  result.final_state = state;
  result.history = history;
  result.history_columns = {'time','dt','cfl','kinetic_energy','enstrophy','div_rms','div_max', ...
                            'net_flux','pressure_residual','pressure_iterations','scalar_mass', ...
                            'scalar_min','scalar_max','nu_volume','nu_bottom','nu_top','step_seconds'};
  result.snapshots = snapshots;
  if state.t >= cfg.time.tEnd, result.status = 'complete';
  else, result.status = 'stopped'; end
  result.analysis = fluidlab_case(cfg.case_id,'analyze',result);
end

function dt = choose_step(state,grid,cfg,target)
  if ~strcmp(cfg.solver.backend,'scalar1d')
    dt = adaptive_timestep(state,grid,cfg,target);
    physicalAcceleration = sum(abs(cfg.physics.force)) + ...
                           cfg.physics.buoyancy*max([0;abs(state.scalar(:))]);
    dt = min(dt,sqrt(cfg.time.CFL*min(grid.dx,grid.dy)/max(physicalAcceleration,realmin)));
    return;
  end
  rate = 0;
  switch cfg.case_id
    case 'linear_advection', rate = abs(cfg.experiment.speed)/grid.dx;
    case 'heat_diffusion'
      if ~strcmp(cfg.solver.integrator,'cn'), rate = 2*cfg.physics.kappa/grid.dx^2; end
    case 'burgers_equation', rate = max(abs(state.scalar(:)))/grid.dx+2*cfg.physics.nu/grid.dx^2;
  end
  dt = min([cfg.time.CFL/rate,cfg.time.dtMax,target-state.t]);
  if dt <= 0 || state.t+dt <= state.t, error('FluidLab:timestep','Cannot advance scalar equation'); end
end

function row = diagnostics(state,grid,cfg,stats)
  div = divergence_error(state.U,state.V,grid);
  row = [state.t,0,0,kinetic_energy(state.U,state.V,grid),enstrophy(state,grid,cfg), ...
         div.rms,div.max,div.netFlux,0,0,NaN,NaN,NaN,NaN,NaN,NaN,0];
  if ~isempty(stats)
    row([2,3,9,10,17]) = [stats.dt,stats.cfl,stats.residual,stats.iterations,stats.stepElapsed];
    if strcmp(cfg.case_id,'linear_advection'), row(3) = stats.dt*abs(cfg.experiment.speed)/grid.dx; end
    if strcmp(cfg.case_id,'burgers_equation'), row(3) = stats.dt*max(abs(state.scalar(:)))/grid.dx; end
  end
  if ~isempty(state.scalar)
    if strcmp(cfg.solver.backend,'scalar1d'), volume = grid.dx;
    else, volume = grid.dx*grid.dy; end
    field = state.scalar;
    if isequal(size(field),size(grid.fluid)), field = field(grid.fluid); end
    row(11:13) = [sum(field(:))*volume,min(field(:)),max(field(:))];
    if strcmp(cfg.case_id,'rayleigh_benard')
      centered = (state.V(1:end-1,:)+state.V(2:end,:))/2;
      row(14:16) = [1+mean((centered.*state.scalar)(:)), ...
                   2*mean(cfg.boundary.temperature(1)-state.scalar(1,:))/grid.dy, ...
                   2*mean(state.scalar(end,:)-cfg.boundary.temperature(2))/grid.dy];
    end
  end
end
