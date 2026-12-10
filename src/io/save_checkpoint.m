function save_checkpoint(path,result)
  directory = fileparts(path);
  if isempty(directory), directory = '.'; end
  if ~exist(directory,'dir'), mkdir(directory); end
  temporary = tempname(directory);
  cleanup = onCleanup(@() remove_temporary(temporary));
  format_version = 1;
  save('-mat7-binary',temporary,'format_version','result');
  [status,message] = rename(temporary,path);
  if status ~= 0, error('FluidLab:checkpoint','Cannot publish checkpoint: %s',message); end
end

function remove_temporary(path)
  if exist(path,'file'), unlink(path); end
end
