function force = buoyancy(temperature, coefficient, grid)
  interior = (temperature(1:end-1,:) + temperature(2:end,:))/2;
  if grid.periodicY
    edge = (temperature(1,:)+temperature(end,:))/2;
    force = coefficient * [edge;interior;edge];
  else
    force = coefficient * [zeros(1,grid.Nx);interior;zeros(1,grid.Nx)];
  end
end
