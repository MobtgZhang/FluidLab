function [U, V] = periodic(U, V, grid)
  if grid.periodicX, U(:,end) = U(:,1); end
  if grid.periodicY, V(end,:) = V(1,:); end
end
