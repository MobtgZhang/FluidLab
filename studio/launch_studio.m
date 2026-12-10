function window = launch_studio()
  if ~any(strcmp('qt',available_graphics_toolkits()))
    error('FluidLab:studio','Studio needs Octave Qt on a display. Use make demo for CLI runs.');
  end
  graphics_toolkit('qt');
  names = fluidlab_case();
  ui = create_layout(names);
  window = ui.window;
  running = false;
  request = '';
  previous = [];
  active = [];
  displayGrid = [];
  liveHistory = [];
  set(ui.experiment,'value',find(strcmp('taylor_green',names)),'callback',@select_case);
  set(ui.view,'callback',@redraw);
  callbacks = {@(~,~) run(false),@(~,~) stop('Paused'),@(~,~) run(true), ...
               @(~,~) stop('Stopped'),@select_case,@export};
  for index = 1:numel(callbacks), set(ui.buttons(index),'callback',callbacks{index}); end
  select_case();

  function select_case(varargin)
    if running, return; end
    previous = [];
    active = [];
    cfg = fluidlab_case(pick(ui.experiment));
    set(ui.nx,'string',num2str(cfg.grid.Nx));
    set(ui.ny,'string',num2str(cfg.grid.Ny));
    if strcmp(cfg.case_id,'rayleigh_benard'), parameter = cfg.physics.Ra;
    else, parameter = cfg.physics.Re; end
    set(ui.reynolds,'string',num2str(parameter));
    set(ui.end_time,'string',num2str(cfg.time.tEnd));
    set(ui.cfl,'string',num2str(cfg.time.CFL));
    select(ui.pressure,cfg.solver.pressure);
    select(ui.advection,cfg.solver.advection);
    select(ui.integrator,cfg.solver.integrator);
    if strcmp(cfg.solver.backend,'scalar1d'), select(ui.view,'Scalar');
    else, select(ui.view,'Vorticity'); end
    set(ui.image,'cdata',zeros(2),'xdata',[0,1],'ydata',[0,1]);
    set(ui.tracers,'xdata',NaN,'ydata',NaN);
    set([ui.energy,ui.residual,ui.divergence],'xdata',NaN,'ydata',NaN);
    set(ui.status,'string','Ready');
  end

  function run(singleStep)
    if running, return; end
    running = true;
    locked = [ui.experiment,ui.nx,ui.ny,ui.reynolds,ui.end_time,ui.cfl, ...
              ui.pressure,ui.advection,ui.integrator,ui.buttons([1,3,5,6])];
    set(locked,'enable','off');
    request = '';
    try
      cfg = fluidlab_case(pick(ui.experiment));
      cfg.grid.Nx = number(ui.nx);
      cfg.grid.Ny = number(ui.ny);
      if strcmp(cfg.case_id,'rayleigh_benard'), cfg.physics.Ra = number(ui.reynolds);
      else, cfg.physics.Re = number(ui.reynolds); end
      cfg.time.tEnd = number(ui.end_time);
      cfg.time.CFL = number(ui.cfl);
      cfg.solver.pressure = pick(ui.pressure);
      cfg.solver.advection = pick(ui.advection);
      cfg.solver.integrator = pick(ui.integrator);
      cfg = validate_config(cfg);
      lastStep = 0;
      liveHistory = [];
      if ~isempty(previous)
        if ~isequaln(cfg,previous.config)
          error('FluidLab:studio','Reset the experiment before changing parameters');
        end
        lastStep = previous.final_state.step;
        liveHistory = previous.history;
      end
      displayGrid = create_mac_grid(cfg.grid,cfg.boundary,cfg.geometry.circle);
      previous = run_simulation(cfg,previous,@observe);
      active = previous.final_state;
      if isgraphics(window)
        update_dashboard(ui,active,displayGrid,cfg,previous.history);
        caption = get(ui.status,'string');
        if strcmp(previous.status,'complete'), request = 'Complete';
        elseif isempty(request), request = 'Step complete'; end
        set(ui.status,'string',[request,'   ',caption]);
      end
    catch failure
      if isgraphics(window), set(ui.status,'string',failure.message); end
    end
    running = false;
    if isgraphics(window), set(locked,'enable','on'); end

    function proceed = observe(state,row)
      active = state;
      if isempty(liveHistory) || liveHistory(end,1) ~= row(1), liveHistory(end+1,:) = row; end
      if isgraphics(window)
        if singleStep || state.step == lastStep || mod(state.step,5)==0
          update_dashboard(ui,state,displayGrid,cfg,liveHistory);
        end
        drawnow();
      end
      proceed = isgraphics(window) && isempty(request) && (~singleStep || state.step<=lastStep);
    end

  end

  function stop(action)
    if running, request = action;
    elseif strcmp(action,'Stopped') && ~isempty(previous)
      set(ui.status,'string','Stopped. Reset to begin a new run.');
    end
  end

  function redraw(varargin)
    if ~running && ~isempty(previous)
      update_dashboard(ui,previous.final_state,previous.grid,previous.config,previous.history);
    end
  end

  function export(varargin)
    if running || isempty(previous), return; end
    try
      directory = export_results(previous);
      frames = previous;
      if frames.snapshots(end).step ~= frames.final_state.step
        frames.snapshots(end+1) = frames.final_state;
      end
      export_frames(frames,fullfile(directory,'figures'),numel(frames.snapshots));
      print(window,fullfile(directory,'dashboard.png'),'-dpng');
      set(ui.status,'string',['Exported ',directory]);
    catch failure
      set(ui.status,'string',failure.message);
    end
  end
end

function value = pick(handle)
  choices = get(handle,'string');
  value = choices{get(handle,'value')};
end

function select(handle,value)
  set(handle,'value',find(strcmp(value,get(handle,'string')),1));
end

function value = number(handle)
  value = str2double(get(handle,'string'));
end
