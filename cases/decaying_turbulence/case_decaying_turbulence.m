function value = case_decaying_turbulence(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.grid.Lx = 2*pi;
      cfg.grid.Ly = 2*pi;
      cfg.solver.backend = 'spectral';
      cfg.solver.integrator = 'ssprk3';
      cfg.physics.Re = 500;
      cfg.time.tEnd = 1;
      cfg.experiment.spectrum = 'broadband';
      value = cfg;
    case 'initialize'
      saved = rng();
      restore = onCleanup(@() rng(saved));
      rng(cfg.seed,'twister');
      modes = spectral_grid(grid);
      wave = sqrt(modes.k2);
      switch cfg.experiment.spectrum
        case 'broadband'
          envelope = wave.^2.*exp(-(wave/4).^2);
        case 'narrow_band'
          envelope = exp(-0.5*((wave-6)/1.5).^2);
        otherwise
          error('FluidLab:turbulence','Choose broadband or narrow_band spectrum');
      end
      omega = real(ifft2(fft2(randn(grid.Ny,grid.Nx)).*envelope));
      value = advance_vorticity(state,grid,cfg,0,omega);
    case 'analyze'
      result = cfg;
      state = result.final_state;
      omega = state.omega_hat;
      modes = spectral_grid(result.grid);
      stream = omega./modes.safeK2;
      velU = real(ifft2(1i*modes.ky.*stream));
      velV = real(ifft2(-1i*modes.kx.*stream));
      value.spectrum = energy_spectrum(velU,velV,result.grid);
      value.kinetic_energy_ratio = result.history(end,4)/max(result.history(1,4),realmin);
      value.enstrophy_ratio = result.history(end,5)/max(result.history(1,5),realmin);
      edge = abs(modes.modeX)>=grid_limit(result.grid.Nx) | abs(modes.modeY)>=grid_limit(result.grid.Ny);
      value.high_mode_enstrophy_fraction = sum(abs(omega(edge)).^2)/max(sum(abs(omega(:)).^2),realmin);
  end
end

function cutoff = grid_limit(count)
  cutoff = max(1,ceil(count/4));
end
