function [coord, elem, Q, mater] = load_mesh_Kozinec(elem_type, path)
%LOAD_MESH_KOZINEC Load the Kozinec mesh, supports and material indices.
  
  % coordinates and Dirichlet nodes
  coord=load([path 'coordinates3.txt'])';
  
  % arrays over finite elements
  elem=load([path 'elements3.txt'])'+1; % vertices  
  mater=load([path 'materials3.txt'])-1;  % material type

  % extensions of the arrays elem and coord in the case of P2 or P4 elements 
  if strcmp(elem_type,'P2')==1
    [coord_mid, elem_mid, ~]= MESH.midpoints_P2(coord,elem);
    coord=[coord, coord_mid];
    elem=[elem; elem_mid];
  end
  if strcmp(elem_type,'P4')==1
    [coord_mid, elem_mid, ~]= MESH.midpoints_P4(coord,elem);
    coord=[coord, coord_mid];
    elem=[elem; elem_mid];
  end

  Q = MESH.displacement_mask_2D(coord);
end
