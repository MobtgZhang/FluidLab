function state = advance_vorticity(state, grid, cfg, dt, initial)
  modes = spectral_grid(grid);
  if nargin == 5
    state.omega_hat = dealias(fft2(initial),modes);
    state.omega_hat(1,1) = 0;
    state.mean_velocity = [mean(state.U(:)),mean(state.V(:))];
  else
    step = @(omega,substep,stage) omega+substep*rhs(omega,modes,cfg.physics.nu,state.mean_velocity);
    switch cfg.solver.integrator
      case 'rk2', state.omega_hat = rk2(step,state.omega_hat,dt);
      case 'ssprk3', state.omega_hat = ssprk3(step,state.omega_hat,dt);
    end
  end
  state.omega_hat = dealias(state.omega_hat,modes);
  state.omega_hat(1,1) = 0;
  stream = state.omega_hat./modes.safeK2;
  vertex = real(ifft2(stream.*exp(-0.5i*(modes.kx*grid.dx+modes.ky*grid.dy))));
  vertex = vertex([1:end,1],[1:end,1]);
  state.U = diff(vertex,1,1)/grid.dy+state.mean_velocity(1);
  state.V = -diff(vertex,1,2)/grid.dx+state.mean_velocity(2);
  state.P(:) = 0;
end

function rate = rhs(omega,modes,nu,meanVelocity)
  stream = omega./modes.safeK2;
  U = real(ifft2(1i*modes.ky.*stream))+meanVelocity(1);
  V = real(ifft2(-1i*modes.kx.*stream))+meanVelocity(2);
  omegaX = real(ifft2(1i*modes.kx.*omega));
  omegaY = real(ifft2(1i*modes.ky.*omega));
  rate = -dealias(fft2(U.*omegaX+V.*omegaY),modes)-nu*modes.k2.*omega;
  rate(1,1) = 0;
end
