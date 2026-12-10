function update_dashboard(ui,state,grid,cfg,history)
  view = get(ui.view,'value');
  [posX,posY] = deal(grid.xc,grid.yc);
  field = zeros(grid.Ny,grid.Nx);
  titleText = 'Vorticity';
  signed = view==1 || view==3;
  switch view
    case 1, field = compute_vorticity(state,grid,cfg);
    case {2,5}
      field = hypot((state.U(:,1:end-1)+state.U(:,2:end))/2, ...
                    (state.V(1:end-1,:)+state.V(2:end,:))/2);
      titleText = 'Speed';
      if view==5, titleText = 'Passive tracers on speed'; end
    case 3
      field = state.P;
      titleText = 'Pressure';
      if ~strcmp(cfg.solver.backend,'mac'), titleText = 'Pressure unavailable for this backend'; end
    case 4
      titleText = 'Scalar';
      if isempty(state.scalar), titleText = 'Scalar unavailable for this case';
      elseif isvector(state.scalar), field = repmat(state.scalar,grid.Ny,1);
      else, field = state.scalar; end
  end
  field(~grid.fluid) = NaN;
  set(ui.image,'xdata',posX([1,end]),'ydata',posY([1,end]),'cdata',field);
  if view==5, set(ui.tracers,'xdata',state.particles(:,1),'ydata',state.particles(:,2));
  else, set(ui.tracers,'xdata',NaN,'ydata',NaN); end
  axis(ui.field,'image','xy');
  xlim(ui.field,[0,grid.Lx]); ylim(ui.field,[0,grid.Ly]);
  if signed
    ramp = linspace(0,1,128)';
    colormap(ui.field,[ramp,0.35+0.65*ramp,0.65+0.35*ramp; ...
                       1-0.35*ramp,1-0.85*ramp,1-0.8*ramp]);
    clim(ui.field,max(eps,max(abs(field(grid.fluid))))*[-1,1]);
  else
    colormap(ui.field,viridis(256));
    clim(ui.field,'auto');
  end
  title(ui.field,titleText);
  set(ui.energy,'xdata',history(:,1),'ydata',history(:,4));
  set(ui.residual,'xdata',history(:,1),'ydata',max(history(:,9),eps));
  set(ui.divergence,'xdata',history(:,1),'ydata',max(history(:,6),eps));
  set(ui.status,'string',sprintf('t %.6g   step %d   dt %.3g   CFL %.3f   RMS div %.3g   pressure residual %.3g', ...
       state.t,state.step,history(end,2),history(end,3),history(end,6),history(end,9)));
end
