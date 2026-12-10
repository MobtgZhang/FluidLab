function [omega, vertex] = compute_vorticity(state, grid, cfg)
  if isfield(state,'omega_hat') && nargout < 2
    omega = real(ifft2(state.omega_hat));
    return;
  end
  lid = 0;
  if nargin >= 3, lid = cfg.boundary.lidSpeed; end
  if grid.periodicY, south = state.U(end,:); north = state.U(1,:);
  else, south = no_slip(state.U(1,:),0); north = no_slip(state.U(end,:),lid); end
  if grid.periodicX, west = state.V(:,end); east = state.V(:,1);
  else
    west = no_slip(state.V(:,1),0);
    if grid.openX, east = state.V(:,end);
    else, east = no_slip(state.V(:,end),0); end
  end
  vertex = diff([west,state.V,east],1,2)/grid.dx - diff([south;state.U;north],1,1)/grid.dy;
  omega = (vertex(1:end-1,1:end-1)+vertex(2:end,1:end-1)+ ...
           vertex(1:end-1,2:end)+vertex(2:end,2:end))/4;
  omega(~grid.fluid) = 0;
end
