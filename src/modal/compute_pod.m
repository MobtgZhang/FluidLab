function model = compute_pod(snapshots,weights,rankLimit,center)
  if nargin < 2 || isempty(weights), weights = ones(rows(snapshots),1); end
  if nargin < 3, rankLimit = min(size(snapshots)); end
  if nargin < 4, center = true; end
  if numel(weights) ~= rows(snapshots) || any(weights(:)<=0) || any(~isfinite(weights(:)))
    error('FluidLab:pod','POD requires one positive finite weight per degree of freedom');
  end
  if isempty(snapshots) || any(~isfinite(snapshots(:))) || rankLimit<1 || rankLimit~=fix(rankLimit)
    error('FluidLab:pod','POD requires finite nonempty snapshots and a positive integer rank');
  end
  weight = sqrt(weights(:));
  model.mean = zeros(rows(snapshots),1);
  if center, model.mean = mean(snapshots,2); end
  [left,singular,right] = svd(weight.*(snapshots-model.mean),'econ');
  model.singular_values = diag(singular);
  keep = 1:min(rankLimit,numel(model.singular_values));
  model.modes = left(:,keep)./weight;
  model.coefficients = singular(keep,keep)*right(:,keep)';
  model.energy_fraction = sum(model.singular_values(keep).^2)/max(sum(model.singular_values.^2),realmin);
end
