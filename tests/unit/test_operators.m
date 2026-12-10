function test_operators()
  original = rng();
  restore = onCleanup(@() rng(original));
  rng(7,'twister');
  cfg = fluidlab_case('taylor_green');
  cfg.grid = struct('Nx',18,'Ny',14,'Lx',3,'Ly',2);
  layouts = {'periodic','periodic',[];'wall','wall',[];'periodic','wall',[]; ...
             'open','wall',[];'open','wall',[1.2,0.95,0.28]};
  for index = 1:rows(layouts)
    cfg.boundary.x = layouts{index,1};
    cfg.boundary.y = layouts{index,2};
    cfg.geometry.circle = layouts{index,3};
    if index == 1, cfg.solver.pressure = 'fft'; else, cfg.solver.pressure = 'direct'; end
    grid = create_mac_grid(cfg.grid,cfg.boundary,cfg.geometry.circle);
    ops = build_poisson_matrix(grid,cfg.solver.pressure);
    pressure = randn(grid.Ny,grid.Nx);
    [gradU,gradV] = gradient_operator(pressure,grid);
    divergence = divergence_operator(gradU,gradV,grid);
    assert(norm(divergence(grid.fluid)+ops.A*pressure(grid.fluid))/norm(divergence(grid.fluid)) < 1e-12);
    assert(issymmetric(ops.A));
    state = struct('U',randn(size(gradU)),'V',randn(size(gradV)),'t',0);
    cfg.boundary.inletSpeed = 0;
    state = apply_velocity_bc(state,grid,cfg,true);
    divergence = divergence_operator(state.U,state.V,grid);
    if grid.periodicX, assert(state.U(:,1),state.U(:,end)); end
    if grid.periodicY, assert(state.V(1,:),state.V(end,:)); end
    if ops.bc.singular
      [onesU,onesV] = gradient_operator(ones(size(pressure)),grid);
      assert(all([onesU(:);onesV(:)]==0));
      assert(abs(sum(divergence(:))) < 1e-12);
    end
    weightU = ones(size(gradU)); weightU(:,[1,end]) = 1/2;
    weightV = ones(size(gradV)); weightV([1,end],:) = 1/2;
    left = sum((pressure.*divergence)(:));
    right = sum((weightU.*gradU.*state.U)(:))+sum((weightV.*gradV.*state.V)(:));
    assert(abs(left+right) < 1e-11);
    dt = 0.03;
    [fixed,stats] = projection_step(state,grid,ops,cfg,dt);
    rhs = -divergence(grid.fluid)/dt;
    corrected = divergence_operator(fixed.U,fixed.V,grid);
    assert(norm(corrected(grid.fluid)-dt*(ops.A*fixed.P(grid.fluid)-rhs)) < 1e-11);
    assert(norm(corrected(:))/sqrt(nnz(grid.fluid)) < 1e-9);
    assert(stats.converged);
    if ops.bc.singular, assert(abs(mean(fixed.P(grid.fluid))) < 1e-12); end
    repeated = projection_step(fixed,grid,ops,cfg,dt);
    assert(repeated.U,fixed.U,1e-12);
    assert(repeated.V,fixed.V,1e-12);
    if index == 2
      original = cfg;
      cfg.solver.pressure = 'pcg';
      cfg.solver.maxIter = 1;
      fail('projection_step(state,grid,ops,cfg,dt)','residual .* exceeds');
      cfg = original;
      state.U(:,end) = 1;
      fail('projection_step(state,grid,ops,cfg,dt)','Incompatible net flux');
    end
  end
end
