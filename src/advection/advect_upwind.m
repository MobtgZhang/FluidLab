function flux = advect_upwind(field, speed, dim, wraps, ghosts)
  if nargin < 5, ghosts = {}; end
  if dim == 1, field = field.'; speed = speed.'; end
  if ~isempty(ghosts) && dim == 1, ghosts = cellfun(@transpose, ghosts, 'UniformOutput', false); end
  if wraps, ghosts = {field(:,end), field(:,1)};
  elseif isempty(ghosts), ghosts = {field(:,1), field(:,end)}; end
  flux = max(speed,0).*[ghosts{1},field] + min(speed,0).*[field,ghosts{2}];
  if dim == 1, flux = flux.'; end
end
