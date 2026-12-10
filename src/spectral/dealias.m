function filtered = dealias(coefficients, modes)
  filtered = coefficients;
  filtered(~modes.keep) = 0;
end
