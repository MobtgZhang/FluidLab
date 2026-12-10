function generate_gallery(directory)
  if nargin < 1, directory = 'gallery'; end
  work = fullfile('results','gallery');
  figures = fullfile(directory,'scientific_figures');
  flow = fullfile(directory,'flow_fields');
  films = fullfile(directory,'animations');
  for path = {work,figures,flow,films}
    if ~exist(path{1},'dir'), mkdir(path{1}); end
  end
  if (isempty(getenv('DISPLAY')) || ~any(strcmp('qt',available_graphics_toolkits()))) && ...
      any(strcmp('gnuplot',available_graphics_toolkits()))
    toolkit = 'gnuplot';
  elseif any(strcmp('qt',available_graphics_toolkits()))
    toolkit = 'qt';
  else
    error('FluidLab:graphics','Gallery export requires a working Qt display or gnuplot');
  end
  graphics_toolkit(toolkit);
  canvas = figure('visible','off','color','white','position',[30,30,1150,720],'__graphics_toolkit__',toolkit);
  cleanup = onCleanup(@() close(canvas));

  cfg = fluidlab_case('taylor_green');
  cfg.solver.advection = 'muscl';
  cfg.solver.integrator = 'rk2';
  cfg.grid.Nx = 64;
  cfg.grid.Ny = 64;
  taylor = simulate(cfg,work);
  grid = taylor.grid;
  state = taylor.final_state;
  exact = fluidlab_case(cfg.case_id,'exact',taylor.config,grid,state.t);
  omega = compute_vorticity(state,grid,cfg);
  limit = max(abs(exact.omega(:)));
  numericAxes = subplot(2,3,1);
  plot_vorticity(state,grid,cfg,numericAxes,limit);
  title(numericAxes,'Numerical vorticity');
  exactAxes = subplot(2,3,2);
  field(exactAxes,grid,exact.omega,'Exact vorticity',[-limit,limit]);
  colormap(exactAxes,colormap(numericAxes));
  field(subplot(2,3,3),grid,abs(omega-exact.omega),'Absolute vorticity error');
  axes(subplot(2,3,[4,5]));
  plot(taylor.history(:,1),taylor.history(:,4)/taylor.history(1,4),'-', ...
       taylor.history(:,1),exp(-4*taylor.config.physics.nu*taylor.history(:,1)),'--','linewidth',1.5);
  xlabel('Time'); ylabel('E/E(0)'); title('Taylor-Green | 64x64 | Re=10 | MUSCL + RK2');
  legend('Numerical','Exact','location','southwest'); grid_on(gca());
  comparison = grid_convergence(work);
  axes(subplot(2,3,6));
  loglog(comparison.taylor_green(:,1),comparison.taylor_green(:,2),'-o','linewidth',1.5);
  xlabel('N'); ylabel('Velocity RMS error'); title('Grid convergence at t=0.2'); grid_on(gca());
  write_figure(canvas,fullfile(figures,'taylor_green.png'));
  export_frames(taylor,fullfile(films,'taylor_green'),12);
  set(0,'currentfigure',canvas);

  plot_velocity(state,grid,subplot(2,2,1));
  plot_streamlines(state,grid,subplot(2,2,2));
  field(subplot(2,2,3),grid,render_lic(state,grid,cfg.seed,16),'LIC, seeded noise',[0.2,0.8]);
  colormap(gca(),gray(256));
  plot_vorticity(state,grid,cfg,subplot(2,2,4),limit);
  write_figure(canvas,fullfile(flow,'lic_atlas.png'));

  cavity = benchmark_cavity(48,100,35,fullfile(work,'cavity'));
  result = cavity.result;
  plot_streamlines(result.final_state,result.grid,subplot(2,2,1));
  plot_velocity(result.final_state,result.grid,subplot(2,2,2));
  axes(subplot(2,2,3));
  plot(result.analysis.u_centerline,result.analysis.y,'-',cavity.reference_u(:,2),cavity.reference_u(:,1),'o');
  xlabel('u at x=0.5'); ylabel('y'); legend('FluidLab','Ghia et al.','location','northwest');
  title(sprintf('Re 100 | u RMSE %.4g',cavity.u_rmse)); grid_on(gca());
  axes(subplot(2,2,4));
  plot(result.analysis.x,result.analysis.v_centerline,'-',cavity.reference_v(:,1),cavity.reference_v(:,2),'o');
  xlabel('x'); ylabel('v at y=0.5'); title(sprintf('Re 100 | v RMSE %.4g',cavity.v_rmse)); grid_on(gca());
  write_figure(canvas,fullfile(figures,'cavity.png'));

  cylinder = benchmark_cylinder(5,fullfile(work,'cylinder'));
  result = cylinder.result;
  export_frames(result,fullfile(films,'cylinder_wake'),18);
  set(0,'currentfigure',canvas);
  plot_vorticity(result.final_state,result.grid,result.config,subplot(2,1,1));
  title('Staircase cylinder, qualitative');
  axes(subplot(2,2,3));
  plot(cylinder.force_series(:,1),cylinder.force_series(:,2:3),'linewidth',1.2);
  xlabel('Time'); ylabel('Estimated coefficient'); legend('Drag','Lift'); grid_on(gca());
  axes(subplot(2,2,4));
  plot(cylinder.frequency,cylinder.lift_power,'linewidth',1.2);
  xlabel('Frequency'); ylabel('Lift power'); title('Transient lift spectrum'); grid_on(gca());
  write_figure(canvas,fullfile(figures,'cylinder_diagnostics.png'));

  cfg = fluidlab_case('double_shear_layer');
  cfg.grid.Nx = 64;
  cfg.grid.Ny = 64;
  cfg.time.tEnd = 1.5;
  cfg.time.outputInterval = 0.1;
  shear = simulate(cfg,work);
  export_frames(shear,fullfile(films,'double_shear_layer'),16);
  set(0,'currentfigure',canvas);
  plot_vorticity(shear.final_state,shear.grid,cfg,subplot(2,1,1));
  title('Double shear layer at t=1.5');
  transverse = arrayfun(@(sample) sum(sample.V(1:end-1,:)(:).^2)*shear.grid.dx*shear.grid.dy/2,shear.snapshots);
  axes(subplot(2,1,2));
  plot([shear.snapshots.t],transverse,'-o'); xlabel('Time'); ylabel('Transverse kinetic energy'); grid_on(gca());
  write_figure(canvas,fullfile(figures,'shear_growth.png'));

  for index = 1:3
    cfg = fluidlab_case('rayleigh_benard');
    cfg.physics.Ra = 10^(index+2);
    thermal = run_simulation(cfg);
    export_results(thermal,fullfile(work,sprintf('thermal_%.0f',cfg.physics.Ra)));
    field(subplot(2,3,index),thermal.grid,thermal.final_state.scalar, ...
          sprintf('Ra %.0g | volume Nu %.3f',cfg.physics.Ra,thermal.analysis.nusselt(1)),[0,1]);
    plot_vorticity(thermal.final_state,thermal.grid,thermal.config,subplot(2,3,index+3));
  end
  write_figure(canvas,fullfile(figures,'thermal_atlas.png'));

  advection = benchmark_advection(work);
  poisson = benchmark_poisson([12,24,48],3,work);
  axes(subplot(1,2,1)); hold on;
  for index = 1:3, plot(advection(index).grid.xc,advection(index).final_state.scalar,'linewidth',1.3); end
  legend('Upwind','MUSCL','WENO5'); xlabel('x'); ylabel('Scalar'); title('Sine transport at t=0.25'); grid_on(gca());
  axes(subplot(1,2,2)); hold on;
  methods = {'direct','pcg','multigrid','fft'};
  for method = methods
    select = strcmp(poisson.rows(:,2),method{1}) & cell2mat(poisson.rows(:,9));
    loglog(cell2mat(poisson.rows(select,1)),cell2mat(poisson.rows(select,4)),'-o','linewidth',1.3);
  end
  set(gca(),'xscale','log','yscale','log');
  legend(methods); xlabel('N'); ylabel('Median solve time (s)'); title('Poisson, relative residual at most 10^{-8}'); grid_on(gca());
  write_figure(canvas,fullfile(figures,'numerical_methods.png'));

  cfg = fluidlab_case('smoke_transport');
  smoke = simulate(cfg,work);
  export_frames(smoke,fullfile(films,'smoke_transport'),12);
  set(0,'currentfigure',canvas);
  samples = reshape([smoke.snapshots.scalar],smoke.grid.Nx*smoke.grid.Ny,[]);
  times = [smoke.snapshots.t];
  training = 1:8;
  held = 9:numel(times);
  pod = compute_pod(samples(:,training),repmat(smoke.grid.dx*smoke.grid.dy,rows(samples),1),3);
  dmd = compute_dmd(samples(:,training),cfg.time.outputInterval,5);
  estimated = real(reconstruct_modes(dmd,times(held)));
  heldError = sqrt(mean((estimated-samples(:,held)).^2,1));
  save('-mat7-binary',fullfile(work,'modal_analysis.mat'),'pod','dmd','training','held','heldError');
  field(subplot(2,2,1),smoke.grid,reshape(pod.modes(:,1),size(smoke.grid.fluid)),'First weighted POD mode');
  axes(subplot(2,2,2)); semilogy(pod.singular_values,'-o'); xlabel('Mode'); ylabel('Singular value'); grid_on(gca());
  axes(subplot(2,2,3)); stem(dmd.frequency,abs(dmd.amplitudes)); xlabel('Frequency'); ylabel('DMD amplitude'); grid_on(gca());
  axes(subplot(2,2,4)); plot(times(held),heldError,'-o'); xlabel('Holdout time'); ylabel('DMD scalar RMSE'); grid_on(gca());
  write_figure(canvas,fullfile(figures,'modal_analysis.png'));
  fprintf('Gallery figures in %s and run data in %s\n',directory,work);
end

function result = simulate(cfg,work)
  result = run_simulation(cfg);
  export_results(result,fullfile(work,cfg.case_id));
end

function field(axisHandle,grid,value,caption,range)
  imagesc(axisHandle,grid.xc,grid.yc,value);
  axis(axisHandle,'image','xy');
  if nargin>=5, clim(axisHandle,range); end
  colormap(axisHandle,viridis(256)); colorbar(axisHandle);
  xlabel(axisHandle,'x'); ylabel(axisHandle,'y'); title(axisHandle,caption);
end

function grid_on(axisHandle)
  grid(axisHandle,'on');
end

function write_figure(canvas,file)
  print(canvas,file,'-dpng','-r120');
  clf(canvas);
end
