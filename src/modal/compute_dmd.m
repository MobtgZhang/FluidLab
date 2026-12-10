function model = compute_dmd(snapshots,dt,rankLimit)
  if nargin < 3, rankLimit = min(rows(snapshots),columns(snapshots)-1); end
  if ~isscalar(dt) || ~isfinite(dt) || dt <= 0 || columns(snapshots)<2 || ...
      any(~isfinite(snapshots(:))) || rankLimit<1 || rankLimit~=fix(rankLimit)
    error('FluidLab:dmd','DMD requires finite equally spaced snapshots, positive dt and integer rank');
  end
  [left,singular,right] = svd(snapshots(:,1:end-1),'econ');
  values = diag(singular);
  keep = 1:min(rankLimit,nnz(values>max(size(snapshots))*eps(values(1))));
  if isempty(keep), error('FluidLab:dmd','Snapshot matrix has zero numerical rank'); end
  mapped = (snapshots(:,2:end)*right(:,keep))./values(keep).';
  [vectors,eigenvalues] = eig(left(:,keep)'*mapped);
  model.eigenvalues = diag(eigenvalues);
  model.modes = mapped*vectors;
  vanishing = abs(model.eigenvalues) <= eps*max([1;abs(model.eigenvalues)]);
  model.modes(:,vanishing) = left(:,keep)*vectors(:,vanishing);
  model.growth = log(complex(model.eigenvalues))/dt;
  model.frequency = imag(model.growth)/(2*pi);
  model.amplitudes = model.modes\snapshots(:,1);
  model.dt = dt;
end
