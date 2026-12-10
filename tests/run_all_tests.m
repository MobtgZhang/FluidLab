function run_all_tests()
  groups = {@test_operators,@test_algorithms,@test_experiments,@test_checkpoint,@test_regression};
  failures = {};
  for index = 1:numel(groups)
    name = func2str(groups{index});
    try
      groups{index}();
      fprintf('PASS %s\n',name);
    catch failure
      failures{end+1} = name;
      fprintf(2,'FAIL %s: %s\n',name,failure.message);
      for frame = 1:numel(failure.stack)
        fprintf(2,'  %s:%d\n',failure.stack(frame).file,failure.stack(frame).line);
      end
    end
  end
  if ~isempty(failures), error('FluidLab:test','Failed groups: %s',strjoin(failures,', ')); end
end
