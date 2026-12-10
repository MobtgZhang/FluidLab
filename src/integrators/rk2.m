function value = rk2(step, initial, dt, blend)
  if nargin < 4, blend = @(first,second,weight) (1-weight)*first+weight*second; end
  first = step(initial,dt,0);
  value = blend(initial, step(first,dt,1), 1/2);
end
