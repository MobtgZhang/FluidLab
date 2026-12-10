function value = laplacian_operator(P, grid)
  [U, V] = gradient_operator(P, grid);
  value = divergence_operator(U, V, grid);
end
