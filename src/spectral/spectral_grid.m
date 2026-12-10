function modes = spectral_grid(grid)
  wave = @(count) [0:ceil(count/2)-1,-floor(count/2):-1];
  [modes.modeX,modes.modeY] = meshgrid(wave(grid.Nx),wave(grid.Ny));
  modes.kx = (2*pi/grid.Lx)*modes.modeX;
  modes.ky = (2*pi/grid.Ly)*modes.modeY;
  modes.k2 = modes.kx.^2+modes.ky.^2;
  modes.safeK2 = modes.k2;
  modes.safeK2(1,1) = 1;
  modes.keep = 3*abs(modes.modeX)<grid.Nx & 3*abs(modes.modeY)<grid.Ny;
end
