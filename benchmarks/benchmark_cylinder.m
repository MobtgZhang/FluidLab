function report = benchmark_cylinder(endTime,directory)
  if nargin < 1, endTime = 4; end
  if nargin < 2, directory = fullfile('results','benchmarks','cylinder-qualitative'); end
  cfg = fluidlab_case('cylinder_wake');
  cfg.time.tEnd = endTime;
  cfg.time.outputInterval = 0.05;
  cfg.io.maxSnapshots = max(2,ceil(endTime/0.05)+1);
  report.result = run_simulation(cfg);
  grid = report.result.grid;
  times = [report.result.snapshots.t]';
  report.force_series = zeros(numel(times),3);
  for index = 1:numel(times)
    force = drag_lift(report.result.snapshots(index),grid,report.result.config);
    report.force_series(index,:) = [times(index),force.coefficient];
  end
  selected = times>=endTime/2;
  lift = report.force_series(selected,3);
  report.frequency = [];
  report.lift_power = [];
  if numel(lift)>=4 && max(abs(diff(times(selected))-0.05))<1e-11
    lift = lift-mean(lift);
    window = 0.5-0.5*cos(2*pi*(0:numel(lift)-1)'/(numel(lift)-1));
    magnitude = abs(fft(lift.*window)).^2/sum(window.^2);
    keep = 1:floor(numel(lift)/2)+1;
    report.frequency = (keep'-1)/(numel(lift)*0.05);
    report.lift_power = magnitude(keep);
  end
  report.classification = 'qualitative, no certified shedding frequency';
  export_results(report.result,directory);
  save('-mat7-binary',fullfile(directory,'forces.mat'),'report');
  fprintf('Qualitative cylinder forces saved to %s\n',directory);
end
