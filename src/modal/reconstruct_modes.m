function reconstructed = reconstruct_modes(model,coordinates)
  if isfield(model,'eigenvalues')
    steps = coordinates(:)'/model.dt;
    if any(steps<0) || any(abs(steps-round(steps))>100*eps*max(1,abs(steps)))
      error('FluidLab:dmd','DMD reconstruction times must lie on the sampling grid');
    end
    reconstructed = model.modes*(model.amplitudes.*(model.eigenvalues.^round(steps)));
  else
    if nargin < 2, coordinates = model.coefficients; end
    reconstructed = model.mean+model.modes*coordinates;
  end
end
