function flux = advect_weno5(field, speed, dim, wraps, ghosts)
  if ~wraps || size(field,dim) < 5
    error('FluidLab:weno', 'WENO5 needs at least five cells along a periodic axis');
  end
  if dim == 1, field = field.'; speed = speed.'; end
  positive = reconstruct(field);
  negative = fliplr(reconstruct(fliplr(field)));
  flux = max(speed,0).*[positive(:,end),positive] + min(speed,0).*[negative,negative(:,1)];
  if dim == 1, flux = flux.'; end
end

function value = reconstruct(field)
  farBack = circshift(field, 2, 2);
  back = circshift(field, 1, 2);
  next = circshift(field, -1, 2);
  farNext = circshift(field, -2, 2);
  betaBack = (13/12)*(farBack-2*back+field).^2 + (farBack-4*back+3*field).^2/4;
  betaMid = (13/12)*(back-2*field+next).^2 + (back-next).^2/4;
  betaNext = (13/12)*(field-2*next+farNext).^2 + (3*field-4*next+farNext).^2/4;
  weightBack = 0.1./(1e-6+betaBack).^2;
  weightMid = 0.6./(1e-6+betaMid).^2;
  weightNext = 0.3./(1e-6+betaNext).^2;
  value = (weightBack.*(2*farBack-7*back+11*field) + weightMid.*(-back+5*field+2*next) ...
          + weightNext.*(2*field+5*next-farNext)) ./ (6*(weightBack+weightMid+weightNext));
end
