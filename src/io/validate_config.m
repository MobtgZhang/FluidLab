function cfg = validate_config(cfg)
  integral(cfg.grid.Nx,4,'grid.Nx');
  integral(cfg.grid.Ny,4,'grid.Ny');
  positive(cfg.grid.Lx,'grid.Lx');
  positive(cfg.grid.Ly,'grid.Ly');
  positive(cfg.physics.Re,'physics.Re');
  if strcmp(cfg.solver.backend,'scalar1d') && ~strcmp(cfg.case_id,'burgers_equation')
    cfg.physics.nu = 0;
  else
    cfg.physics.nu = 1/cfg.physics.Re;
  end
  bounded(cfg.physics.kappa,0,Inf,'physics.kappa');
  bounded(cfg.physics.buoyancy,0,Inf,'physics.buoyancy');
  finite_vector(cfg.physics.force,2,'physics.force');
  positive(cfg.time.tEnd,'time.tEnd');
  positive(cfg.time.outputInterval,'time.outputInterval');
  positive(cfg.time.dtMax,'time.dtMax');
  positive(cfg.time.CFL,'time.CFL');
  bounded(cfg.time.CFL,0,0.5,'time.CFL');
  integral(cfg.time.maxSteps,1,'time.maxSteps');
  integral(cfg.io.maxSnapshots,2,'io.maxSnapshots');
  integral(cfg.seed,0,'seed');
  integral(cfg.particles,0,'particles');
  integral(cfg.solver.maxIter,1,'solver.maxIter');
  positive(cfg.solver.atol,'solver.atol');
  positive(cfg.solver.rtol,'solver.rtol');
  positive(cfg.solver.omega,'solver.omega');
  if cfg.solver.rtol >= 1 || cfg.solver.omega >= 2
    error('FluidLab:config','Require rtol < 1 and 0 < omega < 2');
  end
  choose(cfg.boundary.x,{'periodic','wall','open'},'boundary.x');
  choose(cfg.boundary.y,{'periodic','wall'},'boundary.y');
  choose(cfg.solver.backend,{'mac','scalar1d','spectral'},'solver.backend');
  choose(cfg.solver.pressure,{'direct','jacobi','gauss_seidel','sor','pcg','multigrid','fft'},'solver.pressure');
  choose(cfg.solver.advection,{'upwind','muscl','weno5'},'solver.advection');
  choose(cfg.solver.scalar,{'upwind','muscl','weno5','semi_lagrangian','bfecc'},'solver.scalar');
  choose(cfg.solver.integrator,{'euler','rk2','ssprk3','cn'},'solver.integrator');
  choose(cfg.solver.formulation,{'chorin','incremental'},'solver.formulation');
  if strcmp(cfg.solver.formulation,'incremental') && ...
      (~strcmp(cfg.solver.backend,'mac') || ~strcmp(cfg.solver.integrator,'euler') || strcmp(cfg.boundary.x,'open'))
    error('FluidLab:config','Incremental pressure correction requires Euler MAC with closed or periodic boundaries');
  end
  if strcmp(cfg.solver.integrator,'cn') && ~strcmp(cfg.case_id,'heat_diffusion')
    error('FluidLab:config','Crank–Nicolson is implemented for the periodic heat equation');
  end
  if (strcmp(cfg.solver.backend,'spectral') || any(strcmp('weno5',{cfg.solver.advection,cfg.solver.scalar}))) && ...
      ~strcmp(cfg.solver.integrator,'ssprk3')
    error('FluidLab:config','Spectral and WENO5 require SSPRK3');
  end
  doublyPeriodic = strcmp(cfg.boundary.x,'periodic') && strcmp(cfg.boundary.y,'periodic');
  masked = ~isempty(cfg.geometry.circle);
  if masked
    finite_vector(cfg.geometry.circle,3,'geometry.circle');
    center = cfg.geometry.circle(1:2);
    radius = cfg.geometry.circle(3);
    if radius <= 0 || any(center-radius <= 0) || any(center+radius >= [cfg.grid.Lx,cfg.grid.Ly])
      error('FluidLab:config','The circle must lie strictly inside the domain');
    end
  end
  if strcmp(cfg.solver.backend,'mac')
    if strcmp(cfg.solver.pressure,'fft') && (~doublyPeriodic || masked)
      error('FluidLab:config','FFT pressure requires an unmasked doubly periodic grid');
    end
    if strcmp(cfg.solver.pressure,'multigrid') && (masked || strcmp(cfg.boundary.x,'open'))
      error('FluidLab:config','Multigrid pressure requires an unmasked closed or periodic grid');
    end
    if any(strcmp('weno5',{cfg.solver.advection,cfg.solver.scalar})) && ...
        (~doublyPeriodic || masked || min(cfg.grid.Nx,cfg.grid.Ny)<5)
      error('FluidLab:config','MAC WENO5 requires an unmasked doubly periodic grid with Nx,Ny >= 5');
    end
    if any(strcmp(cfg.solver.scalar,{'semi_lagrangian','bfecc'})) && ...
        (~doublyPeriodic || masked || ~strcmp(cfg.solver.integrator,'euler'))
      error('FluidLab:config','Trajectory transport requires an unmasked periodic grid and Euler coupling');
    end
    if masked && ~strcmp(cfg.solver.advection,'upwind')
      error('FluidLab:config','The stair-step obstacle uses first-order upwind momentum fluxes');
    end
  elseif strcmp(cfg.solver.backend,'spectral')
    if ~doublyPeriodic || masked || ~any(strcmp(cfg.case_id,{'taylor_green','decaying_turbulence'}))
      error('FluidLab:config','Spectral backend requires a supported periodic vorticity initial condition');
    end
  elseif ~doublyPeriodic || masked || ~any(strcmp(cfg.case_id,{'linear_advection','heat_diffusion','burgers_equation'}))
    error('FluidLab:config','The 1-D backend requires a supported periodic scalar equation');
  end
  scalarCase = any(strcmp(cfg.case_id,{'linear_advection','heat_diffusion','burgers_equation'}));
  if scalarCase ~= strcmp(cfg.solver.backend,'scalar1d') || ...
      (strcmp(cfg.case_id,'decaying_turbulence') && ~strcmp(cfg.solver.backend,'spectral'))
    error('FluidLab:config','The selected case requires its native equation backend');
  end
  if strcmp(cfg.case_id,'burgers_equation')
    if ~strcmp(cfg.solver.advection,'upwind')
      error('FluidLab:config','Burgers uses its local Lax–Friedrichs flux');
    end
    choose(cfg.experiment.profile,{'cole_hopf','riemann'},'experiment.profile');
    if strcmp(cfg.experiment.profile,'riemann')
      cfg.physics.nu = 0;
      if cfg.time.tEnd >= cfg.grid.Lx/2
        error('FluidLab:config','End the Burgers Riemann comparison before the shock crosses the periodic seam');
      end
    end
  end
  if strcmp(cfg.case_id,'taylor_green') && (cfg.grid.Lx ~= cfg.grid.Ly || ~doublyPeriodic || masked)
    error('FluidLab:config','The Taylor–Green reference requires a square, unmasked periodic domain');
  end
  if strcmp(cfg.case_id,'linear_advection')
    finite_vector(cfg.experiment.speed,1,'experiment.speed');
    choose(cfg.experiment.profile,{'sine','multi_wave','square'},'experiment.profile');
  end
  if strcmp(cfg.case_id,'heat_diffusion')
    choose(cfg.experiment.profile,{'sine','multi_mode'},'experiment.profile');
  end
  if strcmp(cfg.case_id,'poiseuille_flow')
    choose(cfg.experiment.initial,{'steady','rest'},'experiment.initial');
  end
  if strcmp(cfg.case_id,'smoke_transport')
    choose(cfg.experiment.flow,{'uniform','vortex'},'experiment.flow');
    choose(cfg.experiment.scalar_profile,{'gaussian','double_gaussian'},'experiment.scalar_profile');
  end
  if strcmp(cfg.case_id,'double_shear_layer')
    positive(cfg.experiment.shear_steepness,'experiment.shear_steepness');
    bounded(cfg.experiment.perturbation,0,Inf,'experiment.perturbation');
    integral(cfg.experiment.perturbation_mode,1,'experiment.perturbation_mode');
    if cfg.experiment.perturbation_mode > floor((cfg.grid.Nx-1)/2)
      error('FluidLab:config','The shear perturbation mode must be resolved by the x grid');
    end
  end
  if strcmp(cfg.case_id,'vortex_merging')
    choose(cfg.experiment.interaction,{'co_rotating','dipole'},'experiment.interaction');
    bounded(cfg.experiment.separation,0,0.5,'experiment.separation');
    positive(cfg.experiment.core_radius,'experiment.core_radius');
    positive(cfg.experiment.strength,'experiment.strength');
  end
  if strcmp(cfg.case_id,'rayleigh_benard')
    bounded(cfg.experiment.perturbation,0,Inf,'experiment.perturbation');
    integral(cfg.experiment.horizontal_mode,1,'experiment.horizontal_mode');
    integral(cfg.experiment.secondary_mode,0,'experiment.secondary_mode');
    if cfg.experiment.horizontal_mode > floor((cfg.grid.Nx-1)/2) || ...
        cfg.experiment.secondary_mode > floor((cfg.grid.Nx-1)/2)
      error('FluidLab:config','Convection perturbation modes must be resolved by the x grid');
    end
  end
  if strcmp(cfg.case_id,'decaying_turbulence')
    choose(cfg.experiment.spectrum,{'broadband','narrow_band'},'experiment.spectrum');
  end
  if strcmp(cfg.solver.backend,'scalar1d') && strcmp(cfg.solver.advection,'weno5') && cfg.grid.Nx < 5
    error('FluidLab:config','WENO5 requires Nx >= 5');
  end
  finite_vector(cfg.boundary.lidSpeed,1,'boundary.lidSpeed');
  finite_vector(cfg.boundary.inletSpeed,1,'boundary.inletSpeed');
  if ~isempty(cfg.boundary.temperature)
    finite_vector(cfg.boundary.temperature,2,'boundary.temperature');
    if ~strcmp(cfg.boundary.y,'wall') || masked
      error('FluidLab:config','Fixed wall temperatures require unmasked y walls');
    end
  end
  if strcmp(cfg.case_id,'rayleigh_benard')
    positive(cfg.physics.Pr,'physics.Pr');
    bounded(cfg.physics.Ra,0,Inf,'physics.Ra');
    cfg.physics.Re = 1/cfg.physics.Pr;
    cfg.physics.nu = cfg.physics.Pr;
    cfg.physics.kappa = 1;
    cfg.physics.buoyancy = cfg.physics.Ra*cfg.physics.Pr;
  end
  if cfg.physics.buoyancy ~= 0 && ~any(strcmp(cfg.case_id,{'rayleigh_benard','smoke_transport'}))
    error('FluidLab:config','Buoyancy requires an initialized scalar field');
  end
end

function positive(value,name)
  finite_vector(value,1,name);
  if value <= 0, error('FluidLab:config','%s must be positive',name); end
end

function integral(value,minimum,name)
  bounded(value,minimum,Inf,name);
  if value ~= fix(value), error('FluidLab:config','%s must be an integer',name); end
end

function bounded(value,lower,upper,name)
  finite_vector(value,1,name);
  if value < lower || value > upper, error('FluidLab:config','%s outside supported range',name); end
end

function choose(value,choices,name)
  if ~ischar(value) || ~any(strcmp(value,choices))
    error('FluidLab:config','%s must be one of %s',name,strjoin(choices,', '));
  end
end

function finite_vector(value,count,name)
  if ~isnumeric(value) || ~isreal(value) || numel(value) ~= count || any(~isfinite(value(:)))
    error('FluidLab:config','%s requires %d finite real numeric value(s)',name,count);
  end
end
