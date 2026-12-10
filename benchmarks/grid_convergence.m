function report = grid_convergence(directory)
  if nargin < 1, directory = fullfile('results','benchmarks'); end
  if ~exist(directory,'dir'), mkdir(directory); end
  scalarSizes = [32,64,128];
  flowSizes = [16,32,64];
  profile = {'upwind','muscl','weno5','heat','taylor_green'};
  file = fopen(fullfile(directory,'grid_convergence.csv'),'w');
  if file < 0, error('FluidLab:benchmark','Cannot open convergence report'); end
  cleanup = onCleanup(@() fclose(file));
  fprintf(file,'experiment,N,L2,Linf,observed_order\n');
  for index = 1:numel(profile)
    method = profile{index};
    sizes = scalarSizes;
    if strcmp(method,'heat')
      cfg = fluidlab_case('heat_diffusion');
      cfg.solver.integrator = 'cn';
    elseif strcmp(method,'taylor_green')
      cfg = fluidlab_case('taylor_green');
      cfg.solver.advection = 'muscl';
      cfg.solver.integrator = 'rk2';
      cfg.time.tEnd = 0.2;
      sizes = flowSizes;
    else
      cfg = fluidlab_case('linear_advection');
      cfg.solver.advection = method;
      cfg.solver.integrator = 'ssprk3';
      cfg.time.CFL = 0.1;
      if strcmp(method,'weno5'), cfg.time.tEnd = 0.05; end
    end
    worst = NaN;
    data = zeros(numel(sizes),4);
    for level = 1:numel(sizes)
      count = sizes(level);
      cfg.grid.Nx = count;
      if strcmp(method,'heat'), cfg.time.dtMax = 0.1/count; end
      if strcmp(method,'taylor_green')
        cfg.grid.Ny = count;
        cfg.time.dtMax = 0.5/count;
      end
      result = run_simulation(cfg);
      stats = result.analysis;
      order = log2(worst/stats.L2);
      data(level,:) = [count,stats.L2,stats.Linf,order];
      fprintf(file,'%s,%d,%.12g,%.12g,%.8g\n',method,data(level,:));
      worst = stats.L2;
    end
    report.(method) = data;
    report.configurations.(method) = cfg;
  end
  report.metadata = export_results();
  save('-mat7-binary',fullfile(directory,'grid_convergence.mat'),'report');
  fprintf('Grid convergence saved to %s\n',directory);
end
