function energy = kinetic_energy(U,V,grid)
  weightU = double(grid.activeU);
  weightV = double(grid.activeV);
  weightU(:,[1,end]) = weightU(:,[1,end])/2;
  weightV([1,end],:) = weightV([1,end],:)/2;
  energy = grid.dx*grid.dy*(sum((weightU.*abs(U).^2)(:))+sum((weightV.*abs(V).^2)(:)))/2;
end
