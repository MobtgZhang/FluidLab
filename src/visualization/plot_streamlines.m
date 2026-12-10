function handles = plot_streamlines(state,grid,axesHandle)
  if nargin < 3, axesHandle = gca(); end
  [posX,posY] = meshgrid(grid.xc,grid.yc);
  centerU = (state.U(:,1:end-1)+state.U(:,2:end))/2;
  centerV = (state.V(1:end-1,:)+state.V(2:end,:))/2;
  centerU(~grid.fluid) = NaN;
  centerV(~grid.fluid) = NaN;
  spacing = max(1,ceil(max(grid.Nx,grid.Ny)/16));
  samples = false(size(grid.fluid));
  samples(1:spacing:end,1:spacing:end) = true;
  samples = samples & grid.fluid & hypot(centerU,centerV)>1e-12;
  handles = streamline(axesHandle,posX,posY,centerU,centerV,posX(samples),posY(samples),[0.15,700]);
  axis(axesHandle,'equal','xy');
  xlim(axesHandle,[0,grid.Lx]); ylim(axesHandle,[0,grid.Ly]);
  xlabel(axesHandle,'x'); ylabel(axesHandle,'y'); title(axesHandle,'Streamlines');
end
