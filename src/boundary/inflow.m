function normal = inflow(y, height, meanSpeed)
  fraction = y(:) / height;
  normal = 6 * meanSpeed * fraction .* (1-fraction);
end
