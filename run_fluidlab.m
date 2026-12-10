function result = run_fluidlab(experiment)
  startup;
  if nargin == 0, experiment = 'taylor_green'; end
  if isstruct(experiment), cfg = experiment;
  else, cfg = fluidlab_case(experiment); end
  result = run_simulation(cfg);
  result.output_dir = export_results(result);
  fprintf('FluidLab %s | t=%.6g | %d steps | RMS divergence %.3g | %s\n', ...
          cfg.case_id,result.final_state.t,result.final_state.step,max(result.history(:,6)),result.output_dir);
  if cfg.visualization.enabled
    export_frames(result,fullfile(result.output_dir,'figures'),numel(result.snapshots));
  end
end
