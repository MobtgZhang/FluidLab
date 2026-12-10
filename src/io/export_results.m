function output = export_results(result,directory)
  if nargin == 0
    [unused,architecture] = system('uname -sm');
    root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
    workdir = ['git -C ''',strrep(root,'''','''"''"'''),''' '];
    [status,revision] = system([workdir,'rev-parse HEAD 2>/dev/null']);
    if status ~= 0, revision = 'unknown'; end
    [unused,dirty] = system([workdir,'status --porcelain 2>/dev/null']);
    os = strtrim(architecture);
    if exist('/etc/os-release','file')
      label = regexp(fileread('/etc/os-release'),'(?m)^PRETTY_NAME="?([^"\n]+)','tokens','once');
      if ~isempty(label), os = label{1}; end
    end
    machine = uname();
    [unused,cpu] = system('lscpu 2>/dev/null | sed -n "s/^Model name:[[:space:]]*//p"');
    [unused,memory] = system('head -n 1 /proc/meminfo 2>/dev/null');
    output = struct('octave',version(),'platform',strtrim(architecture),'os',os, ...
                    'kernel',machine.release,'cpu',strtrim(cpu),'memory',strtrim(memory), ...
                    'blas',__octave_config_info__('BLAS_LIBS'),'git_revision',strtrim(revision), ...
                    'git_dirty',~isempty(strtrim(dirty)),'openblas_threads',getenv('OPENBLAS_NUM_THREADS'), ...
                    'omp_threads',getenv('OMP_NUM_THREADS'));
    return;
  end
  if nargin < 2 || isempty(directory)
    directory = new_directory(result.config.io.outputDir);
  elseif ~exist(directory,'dir')
    mkdir(directory);
  end
  config = result.config;
  save('-mat7-binary',fullfile(directory,'config.mat'),'config');
  save_checkpoint(fullfile(directory,'checkpoint.mat'),result);
  write_diagnostics(fullfile(directory,'diagnostics.csv'),result.history_columns,result.history);
  file = fopen(fullfile(directory,'metadata.txt'),'w');
  if file < 0, error('FluidLab:io','Cannot write metadata'); end
  cleanup = onCleanup(@() fclose(file));
  names = fieldnames(result.metadata);
  for index = 1:numel(names)
    value = result.metadata.(names{index});
    if islogical(value), value = num2str(value); end
    fprintf(file,'%s=%s\n',names{index},value);
  end
  fprintf(file,'seed=%d\n',config.seed);
  summary = fopen(fullfile(directory,'summary.md'),'w');
  if summary < 0, error('FluidLab:io','Cannot write summary'); end
  close_summary = onCleanup(@() fclose(summary));
  fprintf(summary,'# %s\n\nStatus %s\n\nTime %.12g, %d steps on %d by %d cells.\n\n', ...
          config.case_id,result.status,result.final_state.t,result.final_state.step,result.grid.Nx,result.grid.Ny);
  fprintf(summary,'Maximum RMS divergence `%.8g` and relative pressure residual `%.8g`.\n', ...
          max(result.history(:,6)),max(result.history(:,9)));
  names = fieldnames(result.analysis);
  for index = 1:numel(names)
    value = result.analysis.(names{index});
    if isnumeric(value) && isscalar(value), fprintf(summary,'\n- `%s` %.12g\n',names{index},value); end
  end
  output = directory;
end

function directory = new_directory(parent)
  if ~exist(parent,'dir'), mkdir(parent); end
  [unused,suffix] = fileparts(tempname(parent));
  directory = fullfile(parent,[strftime('%Y%m%dT%H%M%S',gmtime(time())),'Z-',suffix]);
  [ok,message] = mkdir(directory);
  if ~ok, error('FluidLab:io','Cannot create output directory: %s',message); end
end

function write_diagnostics(path,columns,history)
  file = fopen(path,'w');
  if file < 0, error('FluidLab:io','Cannot write diagnostics'); end
  cleanup = onCleanup(@() fclose(file));
  fprintf(file,'%s\n',strjoin(columns,','));
  fprintf(file,[repmat('%.17g,',1,numel(columns)-1),'%.17g\n'],history.');
end
