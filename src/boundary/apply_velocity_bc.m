function state = apply_velocity_bc(state, grid, cfg, predictor)
  if nargin < 4, predictor = false; end
  if grid.openX
    state.U(:,1) = inflow(grid.yc, grid.Ly, cfg.boundary.inletSpeed);
    if predictor, state.U(:,end) = outflow(state.U(:,end-1)); end
  elseif ~grid.periodicX
    state.U(:,[1,end]) = 0;
  end
  if ~grid.periodicY, state.V([1,end],:) = 0; end
  [state.U, state.V] = periodic(state.U, state.V, grid);
  [state.U, state.V] = immersed_boundary(state.U, state.V, grid);
end
