function [U, V] = immersed_boundary(U, V, grid)
  U(~grid.activeU) = 0;
  V(~grid.activeV) = 0;
end
