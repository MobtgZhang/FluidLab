function [state, stats] = projection_step(state, grid, ops, cfg, dt)
  started = tic();
  divergence = divergence_operator(state.U, state.V, grid);
  rhs = -divergence(grid.fluid) / dt;
  meanRemoved = 0;
  if ops.bc.singular
    fluxScale = sum(abs(state.U(:)))/grid.dx + sum(abs(state.V(:)))/grid.dy;
    if abs(sum(rhs)) * dt > 100*eps*fluxScale
      error('FluidLab:flux', 'Incompatible net flux in a closed or periodic domain');
    end
    meanRemoved = mean(rhs);
    rhs = rhs - meanRemoved;
  end
  solver = cfg.solver;
  free = ops.bc.free;
  pressure = zeros(size(rhs));
  switch solver.pressure
    case 'fft'
      pressure = solve_fft(reshape(rhs,grid.Ny,grid.Nx), grid)(:);
      trace = [norm(rhs); norm(ops.A*pressure-rhs)];
    case 'multigrid'
      [pressure, trace] = solve_multigrid(ops.levels, rhs, solver);
    case 'direct'
      if isfield(ops,'factor')
        [pressure(free), trace] = solve_direct(ops.reduced, rhs(free), ops.factor);
      else
        [pressure(free), trace] = solve_direct(ops.reduced, rhs(free));
      end
    otherwise
      selected = str2func(['solve_', solver.pressure]);
      settings = solver;
      if ops.bc.singular
        settings.atol = solver.atol / sqrt(numel(rhs));
        settings.rtol = solver.rtol / sqrt(numel(rhs));
      end
      [pressure(free), trace] = selected(ops.reduced, rhs(free), settings);
  end
  if ops.bc.singular, pressure = pressure - mean(pressure); end
  stats.absoluteResidual = norm(ops.A*pressure-rhs);
  target = max(solver.atol, solver.rtol*norm(rhs));
  stats.converged = isfinite(stats.absoluteResidual) && stats.absoluteResidual <= target;
  stats.iterations = numel(trace)-1;
  stats.residual = stats.absoluteResidual / max(norm(rhs), solver.atol);
  stats.residualHistory = trace;
  stats.compatibilityCorrection = meanRemoved;
  stats.elapsed = toc(started);
  if ~stats.converged
    error('FluidLab:pressure', '%s residual %.4g exceeds %.4g at t=%.8g after %d iterations', ...
          solver.pressure, stats.absoluteResidual, target, state.t, stats.iterations);
  end
  state.P = zeros(grid.Ny,grid.Nx);
  state.P(grid.fluid) = pressure;
  [gradU, gradV] = gradient_operator(state.P, grid);
  state.U = state.U - dt*gradU;
  state.V = state.V - dt*gradV;
end
