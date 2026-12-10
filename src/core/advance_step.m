function [state, stats] = advance_step(state, grid, ops, cfg, dt)
  initial = state;
  started = tic();
  stats = struct('iterations',0,'residual',0,'absoluteResidual',0,'elapsed',0, ...
                 'converged',true,'residualHistory',[],'compatibilityCorrection',0);
  switch cfg.solver.backend
    case 'scalar1d'
      if strcmp(cfg.solver.integrator,'cn')
        symbol = 4*sin(pi*(0:grid.Nx-1)/grid.Nx).^2/grid.dx^2;
        decay = dt*cfg.physics.kappa*symbol/2;
        state.scalar = real(ifft(fft(state.scalar).*(1-decay)./(1+decay)));
      else
        step = @(value,substep,stage) value + substep*fluidlab_case(cfg.case_id,'rhs', ...
                                                     cfg,grid,value,initial.t+stage*dt);
        state.scalar = integrate(step,state.scalar);
      end
    case 'spectral'
      state = advance_vorticity(state,grid,cfg,dt);
    otherwise
      state = integrate(@projected_stage,state,@blend_state);
  end
  if ~isempty(initial.particles)
    state.particles = trace_particles(initial.particles,(initial.U+state.U)/2, ...
                                      (initial.V+state.V)/2,grid,dt,'rk2');
  end
  state.t = initial.t+dt;
  state.step = initial.step+1;
  stats.dt = dt;
  stats.cfl = dt*(max(abs(initial.U(:)))/grid.dx+max(abs(initial.V(:)))/grid.dy);
  stats.stepElapsed = toc(started);
  if any(~isfinite([state.U(:);state.V(:);state.P(:);state.scalar(:);state.particles(:)]))
    error('FluidLab:nonfinite','Nonfinite state at t=%.12g',state.t);
  end

  function updated = integrate(step,value,varargin)
    switch cfg.solver.integrator
      case 'euler', updated = forward_euler(step,value,dt);
      case 'rk2', updated = rk2(step,value,dt,varargin{:});
      case 'ssprk3', updated = ssprk3(step,value,dt,varargin{:});
    end
  end

  function updated = projected_stage(previous,substep,stage)
    previous.t = initial.t+stage*dt;
    [rhsU,rhsV] = momentum_rhs(previous,grid,cfg);
    incremental = strcmp(cfg.solver.formulation,'incremental');
    if incremental
      [oldU,oldV] = gradient_operator(previous.P,grid);
      rhsU = rhsU-oldU;
      rhsV = rhsV-oldV;
    end
    updated = previous;
    updated.U = previous.U+substep*rhsU;
    updated.V = previous.V+substep*rhsV;
    updated = apply_velocity_bc(updated,grid,cfg,true);
    [updated, stageStats] = projection_step(updated,grid,ops,cfg,substep);
    if incremental, updated.P = previous.P+updated.P; end
    stageStats.iterations = stats.iterations+stageStats.iterations;
    stageStats.elapsed = stats.elapsed+stageStats.elapsed;
    stageStats.residual = max(stats.residual,stageStats.residual);
    stageStats.absoluteResidual = max(stats.absoluteResidual,stageStats.absoluteResidual);
    stats = stageStats;
    if ~isempty(previous.scalar)
      updated.scalar = scalar_transport(previous,grid,cfg,substep);
    end
  end
end

function updated = blend_state(initial, next, weight)
  updated = next;
  updated.U = (1-weight)*initial.U+weight*next.U;
  updated.V = (1-weight)*initial.V+weight*next.V;
  updated.scalar = (1-weight)*initial.scalar+weight*next.scalar;
end
