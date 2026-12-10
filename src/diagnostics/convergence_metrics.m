function stats = convergence_metrics(numerical,exact,weights)
  if nargin < 3, weights = ones(size(numerical)); end
  if ~isequal(size(numerical),size(exact),size(weights)) || any(weights(:)<0) || sum(weights(:))<=0
    error('FluidLab:metrics','Expected matching shapes and nonnegative weights with positive sum');
  end
  difference = numerical-exact;
  stats.L2 = norm(sqrt(weights(:)).*difference(:))/sqrt(sum(weights(:)));
  stats.Linf = max(abs(difference(weights>0)));
end
