function transported = advect_bfecc(field, U, V, grid, dt)
  forward = advect_semi_lagrangian(field,U,V,grid,dt);
  backward = advect_semi_lagrangian(forward,U,V,grid,-dt);
  transported = advect_semi_lagrangian(field+(field-backward)/2,U,V,grid,dt);
end
