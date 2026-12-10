function ghost = no_slip(interior, wallValue)
  ghost = 2 * wallValue - interior;
end
