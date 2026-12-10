function texture = render_lic(state,grid,seed,steps,method)
  if nargin < 3, seed = 42; end
  if nargin < 4, steps = 12; end
  if nargin < 5, method = 'rk2'; end
  saved = rng();
  restore = onCleanup(@() rng(saved));
  rng(seed,'twister');
  noise = rand(grid.Ny,grid.Nx);
  [startX,startY] = meshgrid(grid.xc,grid.yc);
  texture = noise;
  weights = ones(size(noise));
  for direction = [-1,1]
    posX = startX;
    posY = startY;
    alive = grid.fluid;
    step = direction*min(grid.dx,grid.dy)/2;
    for index = 1:steps
      [velU,velV,speed] = tangent(posX,posY);
      if strcmp(method,'rk2') || strcmp(method,'rk4')
        [midU,midV] = tangent(posX+step*velU/2,posY+step*velV/2);
        if strcmp(method,'rk4')
          [nextU,nextV] = tangent(posX+step*midU/2,posY+step*midV/2);
          [endU,endV] = tangent(posX+step*nextU,posY+step*nextV);
          velU = (velU+2*midU+2*nextU+endU)/6;
          velV = (velV+2*midV+2*nextV+endV)/6;
        else
          velU = midU;
          velV = midV;
        end
      elseif ~strcmp(method,'euler')
        error('FluidLab:lic','Choose euler, rk2 or rk4');
      end
      posX = posX+step*velU;
      posY = posY+step*velV;
      if grid.periodicX, posX = mod(posX,grid.Lx); end
      if grid.periodicY, posY = mod(posY,grid.Ly); end
      rowIndex = min(grid.Ny,max(1,floor(posY/grid.dy)+1));
      colIndex = min(grid.Nx,max(1,floor(posX/grid.dx)+1));
      alive = alive & speed>1e-12 & posX>=0 & posX<=grid.Lx & posY>=0 & posY<=grid.Ly ...
                   & grid.fluid(sub2ind(size(noise),rowIndex,colIndex));
      sample = interpolate_fields(noise,grid.xc,grid.yc,posX,posY,grid);
      texture(alive) = texture(alive)+sample(alive);
      weights(alive) = weights(alive)+1;
    end
  end
  texture = texture./weights;
  texture(~grid.fluid) = NaN;

  function [U,V,speed] = tangent(posX,posY)
    U = interpolate_fields(state.U,grid.xf,grid.yc,posX,posY,grid);
    V = interpolate_fields(state.V,grid.xc,grid.yf,posX,posY,grid);
    speed = hypot(U,V);
    U = U./max(speed,1e-12);
    V = V./max(speed,1e-12);
  end
end
