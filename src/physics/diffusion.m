function value = diffusion(field, grid, ghostX, ghostY, mask)
  if nargin < 5, mask = true(size(field)); end
  if grid.periodicX, ghostX = {field(:,end),field(:,1)}; end
  if grid.periodicY, ghostY = {field(end,:),field(1,:)}; end
  west = [ghostX{1},field(:,1:end-1)];
  east = [field(:,2:end),ghostX{2}];
  south = [ghostY{1};field(1:end-1,:)];
  north = [field(2:end,:);ghostY{2}];
  value = (west-2*field+east)/grid.dx^2 + (south-2*field+north)/grid.dy^2;
  value(~mask) = 0;
end
