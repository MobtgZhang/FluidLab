function [solution, trace] = solve_direct(matrix, rhs, factor)
  if nargin < 3, solution = matrix \ rhs;
  else, solution = factor \ (factor' \ rhs); end
  trace = [norm(rhs); norm(rhs - matrix * solution)];
end
