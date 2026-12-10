function bc = pressure_bc(grid)
  bc.singular = ~grid.openX;
  bc.free = (1:nnz(grid.fluid))';
  if bc.singular, bc.free(1) = []; end
end
