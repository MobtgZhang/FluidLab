function report = benchmark_cavity(count,reynolds,endTime,directory)
  if nargin < 1, count = 48; end
  if nargin < 2, reynolds = 100; end
  if nargin < 3, endTime = 35; end
  if nargin < 4, directory = fullfile('results','benchmarks',sprintf('cavity-%d-Re%d',count,reynolds)); end
  cfg = fluidlab_case('lid_driven_cavity');
  cfg.grid.Nx = count;
  cfg.grid.Ny = count;
  cfg.physics.Re = reynolds;
  cfg.time.tEnd = endTime;
  cfg.time.outputInterval = min(2,endTime);
  report.result = run_simulation(cfg);
  analysis = report.result.analysis;
  location = fullfile(fileparts(mfilename('fullpath')),'reference_data');
  data = dlmread(fullfile(location,'ghia_centerlines.csv'),',',1,0);
  column = find([100,400,1000]==reynolds,1)+1;
  report.reference_u = [];
  report.reference_v = [];
  report.u_rmse = NaN;
  report.v_rmse = NaN;
  report.v_rmse_excluding_published_outlier = NaN;
  if ~isempty(column)
    report.reference_u = data(:,[1,column]);
    report.reference_v = data(:,[5,column+4]);
    sampledU = interp1(analysis.y,analysis.u_centerline,report.reference_u(:,1));
    sampledV = interp1(analysis.x,analysis.v_centerline,report.reference_v(:,1));
    report.u_rmse = convergence_metrics(sampledU,report.reference_u(:,2)).L2;
    report.v_rmse = convergence_metrics(sampledV,report.reference_v(:,2)).L2;
    report.u_comparison = [report.reference_u,sampledU,sampledU-report.reference_u(:,2)];
    report.v_comparison = [report.reference_v,sampledV,sampledV-report.reference_v(:,2)];
    if reynolds == 400
      keep = report.reference_v(:,1) ~= 0.9063;
      report.v_rmse_excluding_published_outlier = convergence_metrics(sampledV(keep),report.reference_v(keep,2)).L2;
    end
  end
  report.steady = analysis.steady_rhs_max < 1e-3;
  report.within_target = report.steady && max(report.u_rmse,report.v_rmse)<=0.02;
  export_results(report.result,directory);
  save('-mat7-binary',fullfile(directory,'centerlines.mat'),'report');
  fprintf('Cavity Re %g, %d x %d: u RMSE %.5g, v RMSE %.5g, momentum residual %.5g\n', ...
          reynolds,count,count,report.u_rmse,report.v_rmse,analysis.steady_rhs_max);
  if reynolds == 400
    fprintf('Re 400 sensitivity: v RMSE %.5g with the published x=0.9063 sample omitted\n', ...
            report.v_rmse_excluding_published_outlier);
  end
end
