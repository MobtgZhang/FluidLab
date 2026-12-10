function report = benchmark_poisson(sizes,repeats,directory)
  if nargin < 1, sizes = [12,24,48]; end
  if nargin < 2, repeats = 3; end
  if nargin < 3, directory = fullfile('results','benchmarks'); end
  if ~exist(directory,'dir'), mkdir(directory); end
  cfg = fluidlab_case('taylor_green');
  cfg.solver.rtol = 1e-8;
  cfg.solver.maxIter = 3500;
  names = {'direct','jacobi','gauss_seidel','sor','pcg','multigrid','fft'};
  table = cell(numel(sizes)*numel(names),11);
  row = 0;
  for count = sizes
    cfg.grid.Nx = count;
    cfg.grid.Ny = count;
    grid = create_mac_grid(cfg.grid);
    position = sin(grid.yc')*cos(grid.xc)+cos(3*grid.yc')*sin(2*grid.xc);
    for name = names
      method = name{1};
      assembly = zeros(repeats,1);
      solve = zeros(repeats,1);
      residual = zeros(repeats,1);
      iterations = zeros(repeats,1);
      for repetition = 0:repeats
        timer = tic();
        ops = build_poisson_matrix(grid,method);
        setup = toc(timer);
        rhs = ops.A*position(:);
        rhs = rhs-mean(rhs);
        timer = tic();
        [solution,trace] = compute(ops,rhs,cfg.solver,grid,method);
        seconds = toc(timer);
        if repetition>0
          assembly(repetition) = setup;
          solve(repetition) = seconds;
          residual(repetition) = norm(ops.A*solution-rhs)/norm(rhs);
          iterations(repetition) = numel(trace)-1;
        end
      end
      row = row+1;
      info = whos('ops');
      table(row,:) = {count,method,median(assembly),median(solve),min(solve),max(solve), ...
                      median(iterations),max(residual),all(residual<=cfg.solver.rtol),info.bytes,repeats};
    end
  end
  report = struct('rows',{table},'config',cfg,'metadata',export_results());
  save('-mat7-binary',fullfile(directory,'poisson.mat'),'report');
  file = fopen(fullfile(directory,'poisson.csv'),'w');
  if file < 0, error('FluidLab:benchmark','Cannot open Poisson report'); end
  cleanup = onCleanup(@() fclose(file));
  fprintf(file,'N,method,setup_median_s,solve_median_s,solve_min_s,solve_max_s,iterations,relative_residual,converged,setup_bytes,repeats\n');
  for row = 1:rows(table), fprintf(file,'%d,%s,%.10g,%.10g,%.10g,%.10g,%d,%.12g,%d,%d,%d\n',table{row,:}); end
  fprintf('Poisson comparisons saved to %s\n',directory);
end

function [solution,trace] = compute(ops,rhs,settings,grid,method)
  switch method
    case 'fft'
      solution = solve_fft(reshape(rhs,grid.Ny,grid.Nx),grid)(:);
      trace = [norm(rhs),norm(ops.A*solution-rhs)];
    case 'multigrid'
      [solution,trace] = solve_multigrid(ops.levels,rhs,settings);
    otherwise
      solution = zeros(size(rhs));
      free = ops.bc.free;
      if strcmp(method,'direct')
        [solution(free),trace] = solve_direct(ops.reduced,rhs(free),ops.factor);
      else
        worker = str2func(['solve_',method]);
        settings.rtol = settings.rtol/sqrt(numel(rhs));
        settings.atol = settings.atol/sqrt(numel(rhs));
        [solution(free),trace] = worker(ops.reduced,rhs(free),settings);
      end
      solution = solution-mean(solution);
  end
end
