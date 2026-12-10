function [solution, trace] = solve_sor(matrix, rhs, settings, omega, scheme)
  if nargin < 4, omega = settings.omega; end
  if nargin < 5, scheme = 'sor'; end
  diagonal = full(diag(matrix));
  lower = tril(matrix, -1) + spdiags(diagonal / omega, 0, rows(matrix), rows(matrix));
  solution = zeros(size(rhs));
  residual = rhs;
  trace = zeros(settings.maxIter + 1, 1);
  trace(1) = norm(rhs);
  target = max(settings.atol, settings.rtol * trace(1));
  iteration = 1;
  while iteration <= settings.maxIter && trace(iteration) > target
    if strcmp(scheme, 'jacobi'), correction = omega * residual ./ diagonal;
    else, correction = lower \ residual; end
    solution = solution + correction;
    residual = rhs - matrix * solution;
    iteration = iteration + 1;
    trace(iteration) = norm(residual);
  end
  trace = trace(1:iteration);
end
