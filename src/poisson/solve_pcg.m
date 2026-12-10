function [solution, trace] = solve_pcg(matrix, rhs, settings)
  solution = zeros(size(rhs));
  residual = rhs;
  inverseDiagonal = 1 ./ full(diag(matrix));
  direction = inverseDiagonal .* residual;
  product = residual' * direction;
  trace = zeros(settings.maxIter+1, 1);
  trace(1) = norm(rhs);
  target = max(settings.atol, settings.rtol * trace(1));
  iteration = 1;
  while iteration <= settings.maxIter && trace(iteration) > target
    applied = matrix * direction;
    curvature = direction' * applied;
    if curvature <= 0 || ~isfinite(curvature), break; end
    solution = solution + (product / curvature) * direction;
    residual = rhs - matrix * solution;
    preconditioned = inverseDiagonal .* residual;
    next = residual' * preconditioned;
    direction = preconditioned + (next / product) * direction;
    product = next;
    iteration = iteration + 1;
    trace(iteration) = norm(residual);
  end
  trace = trace(1:iteration);
end
