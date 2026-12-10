function information = doctor()
  information = export_results();
  information.graphics = strjoin(available_graphics_toolkits(),', ');
  for name = {'ffmpeg','gnuplot','gs','xvfb-run'}
    [status,unused] = system(['command -v ',name{1},' >/dev/null']);
    information.(strrep(name{1},'-','_')) = status==0;
  end
  assert(norm(sparse([4,-1;-1,4])*([4,-1;-1,4]\[1;2])-[1;2])<1e-12);
  assert(norm(ifft(fft(1:8))-(1:8))<1e-12);
  names = fieldnames(information);
  lines = cell(numel(names),1);
  for index = 1:numel(names)
    value = information.(names{index});
    if ~ischar(value), value = num2str(value); end
    lines{index} = [names{index},' = ',value];
  end
  text = sprintf('FluidLab doctor\n%s\nSparse solve and FFT checks passed.\n',strjoin(lines,'\n'));
  fprintf('%s',text);
  if ~exist('results','dir'), mkdir('results'); end
  file = fopen(fullfile('results','doctor.txt'),'w');
  if file < 0, error('FluidLab:doctor','Cannot write environment report'); end
  cleanup = onCleanup(@() fclose(file));
  fprintf(file,'%s',text);
end
