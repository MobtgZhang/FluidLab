function grid = create_geometry(grid, obstacle)
  [centerX, centerY] = meshgrid(grid.xc, grid.yc);
  grid.fluid = true(size(centerX));
  if ~isempty(obstacle)
    grid.fluid = hypot(centerX - obstacle(1), centerY - obstacle(2)) >= obstacle(3);
    if all(grid.fluid(:)) || any(~grid.fluid([1,end],:)(:)) || any(~grid.fluid(:,[1,end])(:))
      error('FluidLab:geometry', 'Resolve the circle with solid cells away from external faces');
    end
  end
  grid.activeU = [grid.fluid(:,1), grid.fluid(:,1:end-1) & grid.fluid(:,2:end), grid.fluid(:,end)];
  grid.activeV = [grid.fluid(1,:); grid.fluid(1:end-1,:) & grid.fluid(2:end,:); grid.fluid(end,:)];
  if grid.periodicX
    grid.activeU(:,[1,end]) = repmat(grid.fluid(:,end) & grid.fluid(:,1), 1, 2);
  end
  if grid.periodicY
    grid.activeV([1,end],:) = repmat(grid.fluid(end,:) & grid.fluid(1,:), 2, 1);
  end
end
