function ops = build_poisson_matrix(grid, method)
  if nargin < 2, method = ''; end
  ids = zeros(grid.Ny, grid.Nx);
  count = nnz(grid.fluid);
  ids(grid.fluid) = 1:count;
  west = ids(:,1:end-1); east = ids(:,2:end);
  south = ids(1:end-1,:); north = ids(2:end,:);
  if grid.periodicX, west = [west, ids(:,end)]; east = [east, ids(:,1)]; end
  if grid.periodicY, south = [south; ids(end,:)]; north = [north; ids(1,:)]; end
  from = [west(:); south(:)]; dest = [east(:); north(:)];
  weight = [ones(numel(west),1) / grid.dx^2; ones(numel(south),1) / grid.dy^2];
  keep = from > 0 & dest > 0;
  from = from(keep); dest = dest(keep); weight = weight(keep);
  ops.A = sparse([from; dest; from; dest], [from; dest; dest; from], ...
                 [weight; weight; -weight; -weight], count, count);
  if grid.openX
    outlet = ids(:,end);
    outlet = outlet(outlet > 0);
    ops.A = ops.A + sparse(outlet, outlet, 2/grid.dx^2, count, count);
  end
  ops.bc = pressure_bc(grid);
  ops.reduced = ops.A(ops.bc.free, ops.bc.free);
  if strcmp(method, 'direct')
    ops.factor = chol(ops.reduced);
  end
  if strcmp(method, 'multigrid')
    ops.levels = solve_multigrid(grid, ops.A);
  end
end
