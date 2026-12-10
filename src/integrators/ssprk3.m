function value = ssprk3(step, initial, dt, blend)
  if nargin < 4, blend = @(first,second,weight) (1-weight)*first+weight*second; end
  first = step(initial,dt,0);
  second = blend(initial,step(first,dt,1),1/4);
  value = blend(initial,step(second,dt,1/2),2/3);
end
