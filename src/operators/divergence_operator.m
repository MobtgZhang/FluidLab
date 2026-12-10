function value = divergence_operator(U, V, grid)
  value = diff(U, 1, 2) / grid.dx + diff(V, 1, 1) / grid.dy;
  value(~grid.fluid) = 0;
end
