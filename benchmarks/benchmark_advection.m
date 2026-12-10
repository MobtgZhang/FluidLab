function report = benchmark_advection(directory)
  if nargin < 1, directory = fullfile('results','benchmarks'); end
  if ~exist(directory,'dir'), mkdir(directory); end
  file = fopen(fullfile(directory,'advection.csv'),'w');
  if file < 0, error('FluidLab:benchmark','Cannot open advection report'); end
  cleanup = onCleanup(@() fclose(file));
  fprintf(file,'profile,method,N,L2,Linf,mass_change,undershoot,overshoot,step_seconds\n');
  index = 0;
  for profile = {'sine','square'}
    for method = {'upwind','muscl','weno5'}
      cfg = fluidlab_case('linear_advection');
      cfg.experiment.profile = profile{1};
      cfg.solver.advection = method{1};
      cfg.solver.integrator = 'ssprk3';
      cfg.grid.Nx = 120;
      index = index+1;
      report(index) = run_simulation(cfg);
      stats = report(index).analysis;
      fprintf(file,'%s,%s,%d,%.12g,%.12g,%.12g,%.12g,%.12g,%.8g\n',profile{1},method{1},cfg.grid.Nx, ...
              stats.L2,stats.Linf,stats.scalar_mass_change,stats.undershoot,stats.overshoot,sum(report(index).history(:,17)));
    end
  end
  save('-mat7-binary',fullfile(directory,'advection.mat'),'report');
  fprintf('Advection comparisons saved to %s\n',directory);
end
