function paths = export_frames(result,directory,frameLimit)
  if nargin < 3, frameLimit = numel(result.snapshots); end
  toolkits = available_graphics_toolkits();
  if any(strcmp('qt',toolkits)) && ~isempty(getenv('DISPLAY')), toolkit = 'qt';
  elseif any(strcmp('gnuplot',toolkits)), toolkit = 'gnuplot';
  else, error('FluidLab:graphics','PNG export requires a working Qt display or gnuplot'); end
  graphics_toolkit(toolkit);
  if ~exist(directory,'dir'), mkdir(directory); end
  canvas = figure('visible','off','color','white','position',[20,20,820,520],'__graphics_toolkit__',toolkit);
  close_canvas = onCleanup(@() close(canvas));
  cfg = result.config;
  grid = result.grid;
  indices = unique(round(linspace(1,numel(result.snapshots),min(frameLimit,numel(result.snapshots)))));
  paths = cell(numel(indices),1);
  limit = 0;
  for index = indices
    limit = max(limit,max(abs(compute_vorticity(result.snapshots(index),grid,cfg)(:))));
  end
  for frame = 1:numel(indices)
    clf(canvas);
    axisHandle = axes('parent',canvas);
    state = result.snapshots(indices(frame));
    if isempty(state.scalar)
      plot_vorticity(state,grid,cfg,axisHandle,limit);
    elseif isvector(state.scalar)
      plot(axisHandle,grid.xc,state.scalar,'linewidth',1.5);
      xlabel(axisHandle,'x'); ylabel(axisHandle,'Scalar');
    else
      imagesc(axisHandle,grid.xc,grid.yc,state.scalar);
      scalarRange = [min(result.history(:,12)),max(result.history(:,13))];
      if diff(scalarRange)>0, clim(axisHandle,scalarRange); end
      axis(axisHandle,'image','xy'); colormap(axisHandle,viridis(256)); colorbar(axisHandle);
      xlabel(axisHandle,'x'); ylabel(axisHandle,'y');
    end
    title(axisHandle,sprintf('%s | %d x %d | Re %.4g | t %.4g | %s', ...
          strrep(cfg.case_id,'_',' '),grid.Nx,grid.Ny,cfg.physics.Re,state.t,cfg.solver.advection));
    paths{frame} = fullfile(directory,sprintf('frame_%06d.png',frame));
    print(canvas,paths{frame},'-dpng','-r110');
  end
end
