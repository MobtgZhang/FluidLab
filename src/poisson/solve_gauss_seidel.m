function [solution, trace] = solve_gauss_seidel(matrix, rhs, settings)
  [solution, trace] = solve_sor(matrix, rhs, settings, 1);
end
