function [solution, trace] = solve_multigrid(levels, rhs, settings)
  if nargin == 2
    if ~all(levels.fluid(:)) || levels.openX
      error('FluidLab:multigrid', 'Multigrid supports unmasked periodic or Neumann grids');
    end
    solution = hierarchy(rhs, levels.Nx, levels.Ny, levels.periodicX, levels.periodicY);
    return;
  end
  solution = zeros(size(rhs));
  trace = norm(rhs);
  target = max(settings.atol, settings.rtol * trace(1));
  for iteration = 1:settings.maxIter
    if trace(end) <= target, break; end
    solution = solution + cycle(levels, rhs - levels.matrix * solution);
    solution = solution - mean(solution);
    trace(end+1,1) = norm(rhs - levels.matrix * solution);
  end
end

function level = hierarchy(matrix, nx, ny, wrapX, wrapY)
  level.matrix = matrix;
  if (nx <= 4 || mod(nx,2)) && (ny <= 4 || mod(ny,2))
    level.factor = chol(matrix(2:end,2:end));
    return;
  end
  interpX = prolongation(nx, wrapX);
  interpY = prolongation(ny, wrapY);
  level.interp = kron(interpX, interpY);
  level.scale = columns(level.interp) / rows(level.interp);
  level.inverseDiagonal = 1 ./ full(diag(matrix));
  coarse = level.scale * (level.interp' * matrix * level.interp);
  level.coarse = hierarchy((coarse+coarse')/2, columns(interpX), columns(interpY), wrapX, wrapY);
end

function interp = prolongation(count, wrap)
  if count <= 4 || mod(count,2), interp = speye(count); return; end
  coarse = count / 2;
  base = ceil((1:count)/2);
  neighbor = base + (2*mod(0:count-1,2) - 1);
  if wrap, neighbor = mod(neighbor-1,coarse)+1;
  else, neighbor = min(max(neighbor,1),coarse); end
  interp = sparse([1:count,1:count], [base,neighbor], ...
                  [0.75*ones(1,count),0.25*ones(1,count)], count, coarse);
end

function solution = cycle(level, rhs)
  rhs = rhs - mean(rhs);
  if isfield(level,'factor')
    solution = [0; level.factor \ (level.factor' \ rhs(2:end))];
    solution = solution - mean(solution);
    return;
  end
  solution = zeros(size(rhs));
  for sweep = 1:3
    solution = solution + (2/3)*level.inverseDiagonal.*(rhs-level.matrix*solution);
  end
  residual = level.scale * (level.interp' * (rhs-level.matrix*solution));
  solution = solution + level.interp * cycle(level.coarse, residual);
  for sweep = 1:3
    solution = solution + (2/3)*level.inverseDiagonal.*(rhs-level.matrix*solution);
  end
end
