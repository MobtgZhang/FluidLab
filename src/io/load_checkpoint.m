function result = load_checkpoint(path)
  stored = load(path,'format_version','result');
  if ~isfield(stored,'format_version') || ~isequal(stored.format_version,1) || ...
      ~isfield(stored,'result') || ~isstruct(stored.result) || ...
      ~all(isfield(stored.result,{'config','grid','final_state','history','snapshots','metadata'}))
    error('FluidLab:checkpoint','Invalid or unsupported FluidLab checkpoint');
  end
  result = stored.result;
end
