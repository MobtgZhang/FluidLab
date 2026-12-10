function value = fluidlab_case(name, action, varargin)
  names = {'linear_advection','heat_diffusion','burgers_equation','poiseuille_flow', ...
           'taylor_green','lid_driven_cavity','cylinder_wake','double_shear_layer', ...
           'vortex_merging','smoke_transport','rayleigh_benard','decaying_turbulence'};
  if nargin == 0, value = names; return; end
  if ~ischar(name) || ~any(strcmp(name,names))
    error('FluidLab:case','Choose an experiment from fluidlab_case()');
  end
  if nargin < 2, action = 'configure'; end
  handler = str2func(['case_',name]);
  switch action
    case 'configure'
      cfg.case_id = name;
      cfg.grid = struct('Nx',32,'Ny',32,'Lx',1,'Ly',1);
      cfg.physics = struct('Re',100,'nu',0.01,'kappa',0,'force',[0,0], ...
                           'buoyancy',0,'Pr',1,'Ra',1e3);
      cfg.time = struct('CFL',0.4,'tEnd',0.25,'outputInterval',0.05,'dtMax',0.02,'maxSteps',100000);
      cfg.solver = struct('backend','mac','pressure','direct','advection','upwind', ...
                          'scalar','upwind','integrator','euler','rtol',1e-9,'atol',1e-10, ...
                          'maxIter',2000,'omega',1.5,'formulation','chorin');
      cfg.boundary = struct('x','periodic','y','periodic','lidSpeed',0,'inletSpeed',1,'temperature',[]);
      cfg.geometry = struct('circle',[]);
      cfg.visualization = struct('enabled',false);
      cfg.io = struct('outputDir',fullfile('results',name),'maxSnapshots',100);
      cfg.seed = 42;
      cfg.particles = 0;
      cfg.experiment = struct();
      value = handler(action,cfg);
    case 'analyze'
      result = varargin{1};
      value = handler(action,result);
      value.max_divergence_rms = max(result.history(:,6));
      value.max_pressure_residual = max(result.history(:,9));
      if ~isempty(result.final_state.scalar)
        value.scalar_mass_change = result.history(end,11)-result.history(1,11);
      end
    otherwise
      value = handler(action,varargin{:});
  end
end
