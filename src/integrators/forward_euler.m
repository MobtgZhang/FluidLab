function value = forward_euler(step, initial, dt)
  value = step(initial,dt,0);
end
