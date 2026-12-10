function stats = divergence_error(U,V,grid)
  divergence = divergence_operator(U,V,grid);
  active = divergence(grid.fluid);
  stats = struct('rms',norm(active)/sqrt(numel(active)), 'max',max(abs(active)), ...
                 'netFlux',sum(active)*grid.dx*grid.dy);
end
