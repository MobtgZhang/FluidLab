function test_checkpoint()
  cfg = fluidlab_case('smoke_transport');
  cfg.time.tEnd = 0.061;
  cfg.time.outputInterval = 0.02;
  control = run_simulation(cfg);
  partial = run_simulation(cfg,[],@(state,row) state.step<3);
  assert(strcmp(partial.status,'stopped'));
  directory = tempname();
  mkdir(directory);
  cleanup = onCleanup(@() rmdir(directory,'s'));
  export_results(partial,directory);
  recovered = load_checkpoint(fullfile(directory,'checkpoint.mat'));
  resumed = run_simulation(cfg,recovered);
  assert(resumed.final_state,control.final_state);
  assert(isequaln(resumed.history(:,1:16),control.history(:,1:16)));
  assert(resumed.snapshots,control.snapshots);
  assert(exist(fullfile(directory,'diagnostics.csv'),'file')==2);
  assert(exist(fullfile(directory,'summary.md'),'file')==2);
end
