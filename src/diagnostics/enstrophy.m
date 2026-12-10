function value = enstrophy(state,grid,cfg)
  if nargin < 3, cfg.boundary.lidSpeed = 0; end
  if grid.periodicX && grid.periodicY && all(grid.fluid(:)) && ~isfield(state,'omega_hat')
    [unused,vertex] = compute_vorticity(state,grid,cfg);
    omega = vertex(1:end-1,1:end-1);
  else
    omega = compute_vorticity(state,grid,cfg);
  end
  value = sum(abs(omega(:)).^2)*grid.dx*grid.dy/2;
end
