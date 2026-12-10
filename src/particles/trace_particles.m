function output = trace_particles(positions,U,V,grid,dt,method)
  if nargin < 6, method = 'rk2'; end
  first = velocity(positions);
  switch method
    case 'euler', output = positions+dt*first;
    case 'rk2', output = positions+dt*velocity(positions+dt*first/2);
    case 'rk4'
      second = velocity(positions+dt*first/2);
      third = velocity(positions+dt*second/2);
      fourth = velocity(positions+dt*third);
      output = positions+dt*(first+2*second+2*third+fourth)/6;
    otherwise, error('FluidLab:particles','Choose euler, rk2 or rk4');
  end
  output(:,1) = bound(output(:,1),grid.Lx,grid.periodicX);
  output(:,2) = bound(output(:,2),grid.Ly,grid.periodicY);
  row = min(floor(output(:,2)/grid.dy)+1,grid.Ny);
  col = min(floor(output(:,1)/grid.dx)+1,grid.Nx);
  blocked = ~grid.fluid(sub2ind(size(grid.fluid),row,col));
  output(blocked,:) = positions(blocked,:);

  function samples = velocity(points)
    samples = [interpolate_fields(U,grid.xf,grid.yc,points(:,1),points(:,2),grid), ...
               interpolate_fields(V,grid.xc,grid.yf,points(:,1),points(:,2),grid)];
  end
end

function value = bound(value,length,wrap)
  if wrap, value = mod(value,length);
  else, value = min(max(value,0),length); end
end
