function report = drag_lift(state,grid,cfg)
  report = struct('pressure_force',[0,0],'viscous_force',[0,0], ...
                  'force',[0,0],'coefficient',[NaN,NaN],'method','stair-step face stress estimate');
  if all(grid.fluid(:)), return; end
  U = (state.U(:,1:end-1)+state.U(:,2:end))/2;
  V = (state.V(1:end-1,:)+state.V(2:end,:))/2;
  interfaceX = double(grid.fluid(:,1:end-1))-double(grid.fluid(:,2:end));
  interfaceY = double(grid.fluid(1:end-1,:))-double(grid.fluid(2:end,:));
  pressureX = state.P(:,1:end-1).*grid.fluid(:,1:end-1)+state.P(:,2:end).*grid.fluid(:,2:end);
  pressureY = state.P(1:end-1,:).*grid.fluid(1:end-1,:)+state.P(2:end,:).*grid.fluid(2:end,:);
  velocityX = U(1:end-1,:).*grid.fluid(1:end-1,:)+U(2:end,:).*grid.fluid(2:end,:);
  velocityY = V(:,1:end-1).*grid.fluid(:,1:end-1)+V(:,2:end).*grid.fluid(:,2:end);
  report.pressure_force = [sum((pressureX.*interfaceX)(:))*grid.dy, ...
                           sum((pressureY.*interfaceY)(:))*grid.dx];
  report.viscous_force = 2*cfg.physics.nu*[sum((velocityX.*abs(interfaceY))(:))*grid.dx/grid.dy, ...
                                          sum((velocityY.*abs(interfaceX))(:))*grid.dy/grid.dx];
  report.force = report.pressure_force+report.viscous_force;
  if cfg.boundary.inletSpeed ~= 0
    report.coefficient = report.force/(cfg.boundary.inletSpeed^2*cfg.geometry.circle(3));
  end
end
