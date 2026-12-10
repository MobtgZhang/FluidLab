function test_experiments()
  for name = fluidlab_case()
    cfg = fluidlab_case(name{1});
    cfg.time.tEnd = 0.021;
    cfg.time.outputInterval = 0.01;
    result = run_simulation(cfg);
    assert(strcmp(result.status,'complete'));
    assert([result.snapshots.t],[0,0.01,0.02,0.021],1e-15);
    assert(all(diff(result.history(:,1))>0));
    assert(max(result.history(:,6))<1e-8);
    assert(max(result.history(:,3))<=cfg.time.CFL+1e-12);
  end
  cfg = fluidlab_case('lid_driven_cavity');
  cfg.solver.pressure = 'fft';
  fail('validate_config(cfg)','FFT pressure requires');
  cfg = fluidlab_case('taylor_green');
  cfg.solver.advection = 'weno5';
  fail('validate_config(cfg)','require SSPRK3');
  cfg = fluidlab_case('taylor_green');
  cfg.physics.Re = Inf;
  fail('validate_config(cfg)','physics.Re requires');
  cfg.physics.Re = 10;
  cfg.grid.Nx = 4.5;
  fail('validate_config(cfg)','grid.Nx must be an integer');
end
