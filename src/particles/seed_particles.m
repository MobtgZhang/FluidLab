function positions = seed_particles(grid,count,seed)
  saved = rng();
  restore = onCleanup(@() rng(saved));
  rng(seed,'twister');
  cells = find(grid.fluid);
  [row,column] = ind2sub(size(grid.fluid),cells(randi(numel(cells),count,1)));
  positions = [(column-1+rand(count,1))*grid.dx,(row-1+rand(count,1))*grid.dy];
end
