function handle = plot_velocity(state,grid,axesHandle,arrows)
  if nargin < 3, axesHandle = gca(); end
  if nargin < 4, arrows = true; end
  centerU = (state.U(:,1:end-1)+state.U(:,2:end))/2;
  centerV = (state.V(1:end-1,:)+state.V(2:end,:))/2;
  speed = hypot(centerU,centerV);
  speed(~grid.fluid) = NaN;
  handle = imagesc(axesHandle,grid.xc,grid.yc,speed);
  axis(axesHandle,'image','xy');
  set(axesHandle,'color',[0.85,0.85,0.85]);
  colormap(axesHandle,viridis(256));
  if arrows
    skip = max(1,ceil(max(grid.Nx,grid.Ny)/20));
    rowIndex = 1:skip:grid.Ny;
    colIndex = 1:skip:grid.Nx;
    [posX,posY] = meshgrid(grid.xc(colIndex),grid.yc(rowIndex));
    centerU(~grid.fluid) = NaN;
    centerV(~grid.fluid) = NaN;
    hold(axesHandle,'on');
    quiver(axesHandle,posX,posY,centerU(rowIndex,colIndex),centerV(rowIndex,colIndex),0.9,'k');
    hold(axesHandle,'off');
  end
  colorbar(axesHandle);
  xlabel(axesHandle,'x'); ylabel(axesHandle,'y'); title(axesHandle,'Speed');
end
