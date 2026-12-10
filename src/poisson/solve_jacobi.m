function [solution, trace] = solve_jacobi(matrix, rhs, settings)
  [solution, trace] = solve_sor(matrix, rhs, settings, 2/3, 'jacobi');
end
