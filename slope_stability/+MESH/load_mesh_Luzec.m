function [coord, elem, Q, mater, surf] = load_mesh_Luzec(elem_type, path)
%LOAD_MESH_LUZEC Load the Luzec mesh, supports and material indices.
  
  % coordinates and Dirichlet nodes
  coord=load([path 'coordinates.txt'])';
  coord(1,:)=coord(1,:)-200;
  coord(2,:)=coord(2,:)-30;
  
  % arrays over finite elements
  elem=load([path 'elements.txt'])'+1; % vertices  
  mater=load([path 'materials.txt'])-1;  % material type
  % edges=load('edges.txt')'+1;            % vertices  
  % edge_types=load('edge_type.txt')'+1;   % vertices

  % detection of the surface nodes and extension of the arrays elem and 
  % coord in the case of P2 or P4 elements 
  if strcmp(elem_type,'P1')==1
    surf= MESH.surf_P1_2D(elem);
  end
  if strcmp(elem_type,'P2')==1
    [coord_mid, elem_mid, surf]= MESH.midpoints_P2(coord,elem);
    coord=[coord, coord_mid];
    elem=[elem; elem_mid];
  end
  if strcmp(elem_type,'P4')==1
    [coord_mid, elem_mid, surf]= MESH.midpoints_P4(coord,elem);
    coord=[coord, coord_mid];
    elem=[elem; elem_mid];
  end

  Q = MESH.displacement_mask_2D(coord);
end
