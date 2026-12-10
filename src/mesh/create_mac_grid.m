function grid = create_mac_grid(spec, bc, obstacle)
  if nargin < 2, bc = struct('x', 'periodic', 'y', 'periodic'); end
  if nargin < 3, obstacle = []; end
  grid = spec;
  grid.dx = spec.Lx / spec.Nx;
  grid.dy = spec.Ly / spec.Ny;
  grid.xf = (0:spec.Nx) * grid.dx;
  grid.yf = (0:spec.Ny) * grid.dy;
  grid.xc = grid.xf(1:end-1) + grid.dx / 2;
  grid.yc = grid.yf(1:end-1) + grid.dy / 2;
  grid.periodicX = strcmp(bc.x, 'periodic');
  grid.periodicY = strcmp(bc.y, 'periodic');
  grid.openX = strcmp(bc.x, 'open');
  grid = create_geometry(grid, obstacle);
end
