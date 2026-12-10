function ui = create_layout(names)
  ui.window = figure('name','FluidLab Studio','numbertitle','off','menubar','none', ...
                     'position',[60,60,1140,700],'color',[0.95,0.96,0.97]);
  control = @(style,label,rect) uicontrol(ui.window,'style',style,'string',label, ...
                                        'units','normalized','position',rect,'fontsize',11);
  control('text','FluidLab Studio',[0.02,0.93,0.21,0.048]);
  fields = {'experiment','nx','ny','reynolds','end_time','cfl','pressure','advection','integrator','view'};
  namesUI = {'Experiment','Cells x','Cells y','Re or Ra (thermal)','End time','CFL','Pressure solver', ...
             'Advection','Time integration','View'};
  choices = {names,'','','','','',{'direct','fft','pcg','multigrid','jacobi','gauss_seidel','sor'}, ...
             {'upwind','muscl','weno5'},{'euler','rk2','ssprk3','cn'}, ...
             {'Vorticity','Speed','Pressure','Scalar','Particles'}};
  for index = 1:numel(fields)
    height = 0.89-(index-1)*0.072;
    label = control('text',namesUI{index},[0.03,height,0.19,0.024]);
    set(label,'horizontalalignment','left');
    style = 'edit';
    if iscell(choices{index}), style = 'popupmenu'; end
    ui.(fields{index}) = control(style,choices{index},[0.03,height-0.041,0.19,0.041]);
  end
  labels = {'Run / Resume','Pause','Step','Stop','Reset','Export'};
  for index = 1:numel(labels)
    ui.buttons(index) = control('pushbutton',labels{index},[0.03+0.155*(index-1),0.04,0.14,0.05]);
  end
  ui.status = control('text','Ready',[0.03,0.105,0.94,0.038]);
  set(ui.status,'horizontalalignment','left');
  ui.field = axes('parent',ui.window,'position',[0.31,0.47,0.61,0.45]);
  ui.image = imagesc(ui.field,[0,1],[0,1],zeros(2));
  set(ui.field,'ydir','normal');
  hold(ui.field,'on');
  ui.tracers = plot(ui.field,NaN,NaN,'w.');
  hold(ui.field,'off');
  colorbar(ui.field);
  xlabel(ui.field,'x'); ylabel(ui.field,'y');
  ui.energyAxes = axes('parent',ui.window,'position',[0.32,0.19,0.26,0.18]);
  ui.energy = plot(ui.energyAxes,NaN,NaN,'linewidth',1.5);
  title(ui.energyAxes,'Kinetic energy'); xlabel(ui.energyAxes,'Time');
  ui.residualAxes = axes('parent',ui.window,'position',[0.67,0.19,0.28,0.18]);
  ui.residual = semilogy(ui.residualAxes,NaN,NaN,'linewidth',1.5);
  hold(ui.residualAxes,'on');
  ui.divergence = semilogy(ui.residualAxes,NaN,NaN,'linewidth',1.5);
  hold(ui.residualAxes,'off');
  legend(ui.residualAxes,{'Pressure residual','RMS divergence'},'location','southwest');
  xlabel(ui.residualAxes,'Time');
end
