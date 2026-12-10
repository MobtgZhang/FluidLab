function handle = plot_vorticity(state,grid,cfg,axesHandle,limit)
  if nargin < 4, axesHandle = gca(); end
  omega = compute_vorticity(state,grid,cfg);
  if nargin < 5, limit = max(abs(omega(:))); end
  omega(~grid.fluid) = NaN;
  handle = imagesc(axesHandle,grid.xc,grid.yc,omega);
  axis(axesHandle,'image','xy');
  clim(axesHandle,[-1,1]*max(limit,eps));
  ramp = linspace(0,1,128)';
  palette = [(0.13+0.87*ramp),(0.34+0.66*ramp),(0.62+0.38*ramp); ...
             (1-0.28*ramp),(1-0.86*ramp),(1-0.84*ramp)];
  colormap(axesHandle,palette);
  colorbar(axesHandle);
  xlabel(axesHandle,'x'); ylabel(axesHandle,'y'); title(axesHandle,'Vorticity');
end
