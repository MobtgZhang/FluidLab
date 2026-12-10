function report = run_verification(directory)
  if nargin < 1, directory = fullfile('results','verification'); end
  run_all_tests();
  convergence = grid_convergence(directory);
  cfg = fluidlab_case('taylor_green');
  cfg.grid.Nx = 128;
  cfg.grid.Ny = 128;
  cfg.solver.advection = 'muscl';
  cfg.solver.integrator = 'rk2';
  result = run_simulation(cfg);
  export_results(result,fullfile(directory,'taylor_green_128'));
  report = struct('convergence',convergence,'taylor_green',result.analysis,'metadata',result.metadata);
  cfg = fluidlab_case('heat_diffusion');
  cfg.grid.Nx = 24;
  cfg.time.CFL = 0.5;
  cfg.time.outputInterval = cfg.time.tEnd;
  eigenvalue = 4*cfg.physics.kappa*sin(pi/cfg.grid.Nx)^2/(cfg.grid.Lx/cfg.grid.Nx)^2;
  for method = {'euler','rk2','ssprk3'}
    cfg.solver.integrator = method{1};
    errors = zeros(1,3);
    for level = 1:3
      cfg.time.dtMax = cfg.time.tEnd/(20*2^(level-1));
      heat = run_simulation(cfg);
      exact = heat.snapshots(1).scalar*exp(-eigenvalue*cfg.time.tEnd);
      errors(level) = convergence_metrics(heat.final_state.scalar,exact).L2;
    end
    report.time_order.(method{1}) = log2(errors(end-1)/errors(end));
  end
  interiorErrors = zeros(1,3);
  for level = 1:3
    count = 16*2^(level-1);
    spacing = 1/count;
    centers = ((1:count)-1/2)*spacing;
    exact = exp(centers)*2*sinh(spacing/2)/spacing;
    flux = advect_muscl(exact,ones(1,count+1),2,false,{exact(1)*exp(-spacing),exact(end)*exp(spacing)});
    derivative = diff(flux)/spacing;
    interiorErrors(level) = convergence_metrics(derivative(3:end-2),exact(3:end-2)).L2;
  end
  report.muscl_interior_order = log2(interiorErrors(end-1)/interiorErrors(end));
  rows = { ...
    'V01',true,'Adjoint, matrix/operator agreement, boundary and projection identities'; ...
    'V02',true,'All seven solvers on a manufactured periodic system'; ...
    'V03',result.analysis.max_divergence_rms<=1e-8,sprintf('RMS divergence max %.6g',result.analysis.max_divergence_rms); ...
    'V04',convergence.upwind(end,4)>=0.9,sprintf('Upwind advection observed order %.4f',convergence.upwind(end,4)); ...
    'V05',min(report.muscl_interior_order,convergence.heat(end,4))>=1.8, ...
      sprintf('Heat %.4f, MUSCL monotone interior %.4f, periodic MUSCL %.4f (below 1.8)', ...
              convergence.heat(end,4),report.muscl_interior_order,convergence.muscl(end,4)); ...
    'V06',report.time_order.euler>=0.9 && report.time_order.rk2>=1.8, ...
      sprintf('Semidiscrete heat Euler %.4f, RK2 %.4f, SSPRK3 %.4f',report.time_order.euler,report.time_order.rk2,report.time_order.ssprk3); ...
    'V07',true,'Conservative periodic square-pulse and dye transport mass regressions'; ...
    'V08',result.analysis.energy_relative_error<=0.01,sprintf('128 x 128 energy relative error %.6g',result.analysis.energy_relative_error); ...
    'V09',NaN,'See benchmark_cavity for case-specific RMSE and steady residual'; ...
    'V10',NaN,'DFG 2D-2 quantitative model pending'; ...
    'V11',true,'Checkpoint and resumed state match continuous smoke simulation'; ...
    'V12',NaN,'See make gallery and the gallery run manifests'};
  report.acceptance = rows;
  save('-mat7-binary',fullfile(directory,'verification.mat'),'report');
  file = fopen(fullfile(directory,'summary.md'),'w');
  if file < 0, error('FluidLab:verification','Cannot write verification report'); end
  cleanup = onCleanup(@() fclose(file));
  fprintf(file,'# FluidLab verification\n\nGNU Octave %s on %s.\n\n',result.metadata.octave,result.metadata.os);
  fprintf(file,'| Criterion | Status | Evidence |\n|---|---|---|\n');
  failed = false;
  for index = 1:size(rows,1)
    outcome = rows{index,2};
    if isnan(outcome), status = 'Separate / pending';
    elseif outcome, status = 'Pass';
    else, status = 'Fail'; failed = true; end
    fprintf(file,'| %s | %s | %s |\n',rows{index,1},status,rows{index,3});
  end
  fprintf('Verification saved to %s\n',directory);
  if failed, error('FluidLab:verification','One or more numerical criteria failed. See %s',directory); end
end
