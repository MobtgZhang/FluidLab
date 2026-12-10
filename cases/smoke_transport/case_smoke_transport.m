function value = case_smoke_transport(action,cfg,grid,state)
  switch action
    case 'configure'
      cfg.solver.pressure = 'fft';
      cfg.solver.scalar = 'muscl';
      cfg.physics.kappa = 5e-4;
      cfg.particles = 80;
      cfg.time.tEnd = 0.5;
      cfg.experiment.flow = 'uniform';
      cfg.experiment.scalar_profile = 'gaussian';
      value = cfg;
    case 'initialize'
      value = state;
      switch cfg.experiment.flow
        case 'uniform'
          value.U = 0.8*ones(size(state.U));
          value.V = 0.2*ones(size(state.V));
        case 'vortex'
          [vertexX,vertexY] = meshgrid(grid.xf,grid.yf);
          stream = 0.8/(2*pi)*cos(2*pi*vertexX/grid.Lx).*cos(2*pi*vertexY/grid.Ly);
          value.U = diff(stream,1,1)/grid.dy;
          value.V = -diff(stream,1,2)/grid.dx;
        otherwise
          error('FluidLab:smoke','Choose uniform or vortex flow');
      end
      [posX,posY] = meshgrid(grid.xc/grid.Lx,grid.yc/grid.Ly);
      switch cfg.experiment.scalar_profile
        case 'gaussian'
          value.scalar = exp(-100*((posX-0.25).^2+(posY-0.45).^2));
        case 'double_gaussian'
          first = exp(-160*((posX-0.25).^2+(posY-0.45).^2));
          second = 0.7*exp(-100*((posX-0.72).^2+(posY-0.62).^2));
          value.scalar = first+second;
        otherwise
          error('FluidLab:smoke','Choose gaussian or double_gaussian scalar profile');
      end
    case 'analyze'
      result = cfg;
      value.relative_mass_change = result.history(end,11)/result.history(1,11)-1;
      value.peak_scalar = max(result.final_state.scalar(:));
      concentration = result.final_state.scalar;
      mass = sum(concentration(:))*result.grid.dx*result.grid.dy;
      [posX,posY] = meshgrid(result.grid.xc,result.grid.yc);
      value.centroid = [sum(posX(:).*concentration(:)),sum(posY(:).*concentration(:))]/mass;
      centerX = posX-value.centroid(1);
      centerY = posY-value.centroid(2);
      value.covariance = [sum(centerX(:).^2.*concentration(:)), ...
                          sum(centerX(:).*centerY(:).*concentration(:)); ...
                          sum(centerX(:).*centerY(:).*concentration(:)), ...
                          sum(centerY(:).^2.*concentration(:))]*result.grid.dx*result.grid.dy/mass;
      value.scalar_variance = mean((concentration(:)-mean(concentration(:))).^2);
  end
end
