function [U, V] = gradient_operator(P, grid)
  U = [zeros(grid.Ny,1), diff(P,1,2) / grid.dx, zeros(grid.Ny,1)];
  V = [zeros(1,grid.Nx); diff(P,1,1) / grid.dy; zeros(1,grid.Nx)];
  if grid.periodicX
    U(:,1) = (P(:,1) - P(:,end)) / grid.dx;
    U(:,end) = U(:,1);
  elseif grid.openX
    U(:,end) = -2 * P(:,end) / grid.dx;
  end
  if grid.periodicY
    V(1,:) = (P(1,:) - P(end,:)) / grid.dy;
    V(end,:) = V(1,:);
  end
  U(~grid.activeU) = 0;
  V(~grid.activeV) = 0;
end
