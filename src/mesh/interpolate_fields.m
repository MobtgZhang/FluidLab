function values = interpolate_fields(field, coordsX, coordsY, queryX, queryY, grid)
  [coordsX, queryX, field] = extend(coordsX, queryX, field, grid.Lx, grid.periodicX);
  [coordsY, queryY, transposed] = extend(coordsY, queryY, field.', grid.Ly, grid.periodicY);
  values = reshape(interp2(coordsX, coordsY, transposed.', queryX(:), queryY(:), 'linear'), size(queryX));
end

function [coords, query, field] = extend(coords, query, field, length, wraps)
  if wraps
    query = mod(query,length);
    if abs(coords(end)-coords(1)-length) <= 10*eps(length)
      coords(end) = [];
      field(:,end) = [];
    end
    coords = [coords(end)-length,coords,coords(1)+length];
    field = [field(:,end),field,field(:,1)];
  else
    query = min(max(query,coords(1)),coords(end));
  end
end
