function state = initialize_state(cfg, grid)
  state = struct('U',zeros(grid.Ny,grid.Nx+1), 'V',zeros(grid.Ny+1,grid.Nx), ...
                 'P',zeros(grid.Ny,grid.Nx),'scalar',[],'particles',zeros(0,2),'t',0,'step',0);
  state = fluidlab_case(cfg.case_id,'initialize',cfg,grid,state);
  if cfg.particles > 0, state.particles = seed_particles(grid,cfg.particles,cfg.seed); end
  state = apply_velocity_bc(state,grid,cfg,true);
end
