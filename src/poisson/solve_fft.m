function solution = solve_fft(rhs, grid)
  if ~grid.periodicX || ~grid.periodicY || ~all(grid.fluid(:))
    error('FluidLab:fft', 'FFT Poisson requires an unmasked doubly periodic grid');
  end
  if abs(sum(rhs(:))) > 100 * eps * sum(abs(rhs(:)))
    error('FluidLab:flux', 'FFT right hand side has a nonzero mean');
  end
  symbol = 4 * sin(pi*(0:grid.Nx-1)/grid.Nx).^2 / grid.dx^2 ...
         + 4 * sin(pi*(0:grid.Ny-1)'/grid.Ny).^2 / grid.dy^2;
  symbol(1,1) = 1;
  coefficients = fft2(rhs) ./ symbol;
  coefficients(1,1) = 0;
  solution = real(ifft2(coefficients));
end
