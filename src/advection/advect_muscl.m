function flux = advect_muscl(field, speed, dim, wraps, ghosts)
  if nargin < 5, ghosts = {}; end
  if dim == 1, field = field.'; speed = speed.'; end
  if ~isempty(ghosts) && dim == 1, ghosts = cellfun(@transpose, ghosts, 'UniformOutput', false); end
  if wraps, ghosts = {field(:,end),field(:,1)};
  elseif isempty(ghosts), ghosts = {field(:,1),field(:,end)}; end
  changes = diff([ghosts{1},field,ghosts{2}],1,2);
  back = changes(:,1:end-1);
  next = changes(:,2:end);
  slope = (sign(back) == sign(next)) .* sign(back) .* ...
          min(abs((back+next)/2), 2*min(abs(back),abs(next)));
  left = field + slope/2;
  right = field - slope/2;
  if wraps, ghosts = {left(:,end),right(:,1)}; end
  flux = max(speed,0).*[ghosts{1},left] + min(speed,0).*[right,ghosts{2}];
  if dim == 1, flux = flux.'; end
end
