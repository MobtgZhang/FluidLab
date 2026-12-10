function updated = scalar_transport(state, grid, cfg, dt)
  field = state.scalar;
  switch cfg.solver.scalar
    case {'semi_lagrangian','bfecc'}
      selected = str2func(['advect_', cfg.solver.scalar]);
      updated = selected(field,state.U,state.V,grid,dt);
    otherwise
      selected = str2func(['advect_', cfg.solver.scalar]);
      fluxX = selected(field,state.U,2,grid.periodicX);
      fluxY = selected(field,state.V,1,grid.periodicY);
      updated = field - dt * divergence_operator(fluxX,fluxY,grid);
  end
  if cfg.physics.kappa > 0
    if isempty(cfg.boundary.temperature)
      ghostY = {field(1,:),field(end,:)};
    else
      ghostY = {no_slip(field(1,:),cfg.boundary.temperature(1)), ...
                no_slip(field(end,:),cfg.boundary.temperature(2))};
    end
    if all(grid.fluid(:))
      laplacian = diffusion(field,grid,{field(:,1),field(:,end)},ghostY);
    else
      laplacian = laplacian_operator(field,grid);
    end
    updated = updated + dt*cfg.physics.kappa*laplacian;
  end
  updated(~grid.fluid) = 0;
end
