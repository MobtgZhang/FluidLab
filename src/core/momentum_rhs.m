function [dU, dV] = momentum_rhs(state, grid, cfg)
  U = state.U;
  V = state.V;
  if grid.periodicX, U = U(:,1:end-1); end
  if grid.periodicY, V = V(1:end-1,:); end
  method = str2func(['advect_',cfg.solver.advection]);
  dU = component(U, state.V, grid.dx, grid.dy, grid.periodicX, grid.periodicY, ...
                 cfg.boundary.lidSpeed, false, method, cfg.physics.nu);
  dV = component(V.', state.U.', grid.dy, grid.dx, grid.periodicY, grid.periodicX, ...
                 0, grid.openX, method, cfg.physics.nu).';
  if grid.periodicX, dU(:,end+1) = dU(:,1); end
  if grid.periodicY, dV(end+1,:) = dV(1,:); end
  dU = dU + cfg.physics.force(1);
  dV = dV + cfg.physics.force(2);
  if cfg.physics.buoyancy ~= 0
    dV = dV + buoyancy(state.scalar,cfg.physics.buoyancy,grid);
  end
end

function rhs = component(field, cross, stepX, stepY, wrapX, wrapY, lid, openY, method, nu)
  if wrapX
    ghostX = {field(:,end),field(:,1)};
    cross = (cross+circshift(cross,1,2))/2;
  else
    ghostX = {field(:,1),field(:,end)};
    cross = [cross(:,1),(cross(:,1:end-1)+cross(:,2:end))/2,cross(:,end)];
  end
  if wrapY
    ghostY = {field(end,:),field(1,:)};
  else
    endGhost = no_slip(field(end,:),lid);
    if openY, endGhost = outflow(field(end,:)); end
    ghostY = {no_slip(field(1,:),0),endGhost};
  end
  paddedX = [ghostX{1},field,ghostX{2}];
  advecting = (paddedX(:,1:end-1)+paddedX(:,2:end))/2;
  fluxX = method(field,advecting,2,wrapX,ghostX);
  fluxY = method(field,cross,1,wrapY,ghostY);
  rhs = -diff(fluxX,1,2)/stepX-diff(fluxY,1,1)/stepY;
  if nu > 0
    layout = struct('dx',stepX,'dy',stepY,'periodicX',wrapX,'periodicY',wrapY);
    rhs = rhs + nu*diffusion(field,layout,ghostX,ghostY);
  end
end
