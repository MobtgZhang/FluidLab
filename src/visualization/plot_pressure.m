function handle = plot_pressure(state,grid,axesHandle)
  if nargin < 3, axesHandle = gca(); end
  if isfield(state,'omega_hat'), error('FluidLab:plot','The spectral backend does not recover pressure'); end
  pressure = state.P;
  limit = max(abs(pressure(grid.fluid)));
  pressure(~grid.fluid) = NaN;
  handle = imagesc(axesHandle,grid.xc,grid.yc,pressure);
  axis(axesHandle,'image','xy');
  clim(axesHandle,[-1,1]*max(limit,eps));
  ramp = linspace(0,1,128)';
  colormap(axesHandle,[ramp,0.35+0.65*ramp,0.65+0.35*ramp; ...
                       1-0.35*ramp,1-0.85*ramp,1-0.8*ramp]);
  if limit > 1e-12 && max(pressure(grid.fluid)) > min(pressure(grid.fluid))
    hold(axesHandle,'on');
    contour(axesHandle,grid.xc,grid.yc,pressure,7,'linecolor',[0.28,0.28,0.28]);
    hold(axesHandle,'off');
  end
  colorbar(axesHandle);
  if grid.openX, caption = 'Pressure (zero at outlet)';
  else, caption = 'Pressure (zero mean)'; end
  xlabel(axesHandle,'x'); ylabel(axesHandle,'y'); title(axesHandle,caption);
end
