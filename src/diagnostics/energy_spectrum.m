function spectrum = energy_spectrum(U,V,grid)
  modes = spectral_grid(grid);
  width = 2*pi/max(grid.Lx,grid.Ly);
  shells = floor(sqrt(modes.k2)/width+0.5);
  energy = (abs(fft2(U)).^2+abs(fft2(V)).^2)*(grid.Lx*grid.Ly/(2*numel(U)^2));
  spectrum.energy = accumarray(shells(:)+1,energy(:));
  spectrum.wave_number = width*(0:numel(spectrum.energy)-1)';
  spectrum.total = sum(spectrum.energy);
end
