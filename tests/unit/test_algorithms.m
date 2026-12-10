function test_algorithms()
  cfg = fluidlab_case('taylor_green');
  cfg.grid.Nx = 12;
  cfg.grid.Ny = 8;
  grid = create_mac_grid(cfg.grid);
  ops = build_poisson_matrix(grid,'multigrid');
  exact = sin(grid.yc')*cos(grid.xc);
  rhs = ops.A*exact(:);
  rhs = rhs-mean(rhs);
  rhsReduced = rhs(ops.bc.free);
  cfg.solver.maxIter = 20000;
  cfg.solver.rtol = 1e-10;
  methods = {@solve_jacobi,@solve_gauss_seidel,@solve_sor,@solve_pcg};
  direct = solve_direct(ops.reduced,rhsReduced);
  for index = 1:numel(methods)
    [answer,trace] = methods{index}(ops.reduced,rhsReduced,cfg.solver);
    assert(trace(end)/trace(1)<1e-8);
    assert(norm(answer-direct)/norm(direct)<1e-7);
    zero = methods{index}(ops.reduced,zeros(size(rhsReduced)),cfg.solver);
    assert(all(zero==0));
  end
  answer = solve_multigrid(ops.levels,rhs,cfg.solver);
  assert(norm(ops.A*answer-rhs)/norm(rhs)<1e-8);
  fftAnswer = solve_fft(reshape(rhs,grid.Ny,grid.Nx),grid);
  assert(norm(fftAnswer(:)-answer)/norm(answer)<1e-8);
  integrators = {@forward_euler,@rk2,@ssprk3};
  step = @(value,dt,stage) (1-dt)*value;
  for index = 1:numel(integrators)
    coarse = integrate(integrators{index},step,20);
    fine = integrate(integrators{index},step,40);
    assert(log2(abs(coarse-exp(-1))/abs(fine-exp(-1))) > index-0.1);
  end
  speedU = ones(grid.Ny,grid.Nx+1);
  speedV = -ones(grid.Ny+1,grid.Nx);
  for method = {@advect_upwind,@advect_muscl,@advect_weno5}
    fluxU = method{1}(ones(size(exact)),speedU,2,true);
    fluxV = method{1}(ones(size(exact)),speedV,1,true);
    assert(norm(divergence_operator(fluxU,fluxV,grid)(:))<1e-13);
  end
  shifted = advect_semi_lagrangian(exact,speedU,0*speedV,grid,grid.dx);
  assert(shifted,circshift(exact,1,2),1e-13);
  corrected = advect_bfecc(exact,speedU,0*speedV,grid,grid.dx);
  assert(corrected,shifted,1e-13);
  positions = [grid.Lx-grid.dx/2,grid.dy/2];
  assert(trace_particles(positions,speedU,0*speedV,grid,grid.dx,'rk4'),[grid.dx/2,grid.dy/2],1e-13);
  spectrum = energy_spectrum(exact,-exact,grid);
  assert(spectrum.total,sum(exact(:).^2)*grid.dx*grid.dy,1e-12);
  snapshots = [cos(0.2*(0:11));sin(0.2*(0:11))];
  pod = compute_pod(snapshots,[1;2],2);
  assert(reconstruct_modes(pod),snapshots,1e-12);
  dmd = compute_dmd(snapshots(:,1:8),0.2,2);
  assert(real(reconstruct_modes(dmd,0.2*(8:11))),snapshots(:,9:12),1e-12);
  wind = struct('U',speedU,'V',0*speedV);
  texture = render_lic(wind,grid,10,4,'rk4');
  assert(all(texture(:)>0 & texture(:)<1));
  assert(texture,render_lic(wind,grid,10,4,'rk4'));
end

function value = integrate(method,step,count)
  value = 1;
  for iteration = 1:count, value = method(step,value,1/count); end
end
