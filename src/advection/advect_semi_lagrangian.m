function transported = advect_semi_lagrangian(field, U, V, grid, dt)
  [posX, posY] = meshgrid(grid.xc,grid.yc);
  centerU = (U(:,1:end-1)+U(:,2:end))/2;
  centerV = (V(1:end-1,:)+V(2:end,:))/2;
  midX = posX-dt*centerU/2;
  midY = posY-dt*centerV/2;
  velU = interpolate_fields(U,grid.xf,grid.yc,midX,midY,grid);
  velV = interpolate_fields(V,grid.xc,grid.yf,midX,midY,grid);
  transported = interpolate_fields(field,grid.xc,grid.yc,posX-dt*velU,posY-dt*velV,grid);
end
