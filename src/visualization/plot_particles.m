function handle = plot_particles(state,grid,axesHandle)
  if nargin < 3, axesHandle = gca(); end
  handle = plot(axesHandle,state.particles(:,1),state.particles(:,2),'.','markersize',8);
  axis(axesHandle,'equal','xy');
  xlim(axesHandle,[0,grid.Lx]); ylim(axesHandle,[0,grid.Ly]);
  xlabel(axesHandle,'x'); ylabel(axesHandle,'y'); title(axesHandle,'Passive tracers');
end
