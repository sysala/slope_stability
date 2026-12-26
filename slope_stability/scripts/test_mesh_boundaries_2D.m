function test_mesh_boundaries_2D()
% Run from slope_stability with addpath('scripts'), then test_mesh_boundaries_2D.
for order = [1 2 4]
    kind = sprintf('P%d', order);
    [xy, elem, Q, ~, surf] = MESH.load_mesh_Franz_dam(kind, 'meshes/Franz_dam/');
    check_edges(xy, elem, surf, order, 208);
    check_supports(xy, Q, -600, 600, -400);

    [xy, elem, Q, ~, surf] = MESH.load_mesh_Luzec(kind, 'meshes/Luzec/');
    check_edges(xy, elem, surf, order, 368);
    check_supports(xy, Q, 0, 130, 0);

    [xy, ~, Q] = MESH.load_mesh_Kozinec(kind, 'meshes/Kozinec/');
    check_supports(xy, Q, 1, 259, 0);
    fprintf('%s boundary checks passed.\n', kind);
end
end

function check_edges(xy, elem, surf, order, n)
% Extract edges with just one incident triangle, independently of MESH.
pairs = [elem([1 2],:), elem([2 3],:), elem([3 1],:)]';
[~, first, group] = unique(sort(pairs,2), 'rows');
boundary = pairs(first(accumarray(group,1) == 1), :);
if order ~= 4
    boundary = fliplr(boundary);  % P1 and P2 store the reverse orientation.
end
assert(isequal(size(surf), [order+1 n]));
assert(isequal(sortrows(surf(1:2,:)'), sortrows(boundary)));
assert(numel(unique(surf(:))) == order*n);

% Check the order of the midpoint and the two optional quarter points.
a = xy(:,surf(1,:));
b = xy(:,surf(2,:));
fractions = [1/2 1/4 3/4];
for k = 1:order-1
    expected = a + fractions(k) * (b-a);
    delta = xy(:,surf(k+2,:)) - expected;
    assert(max(abs(delta(:))) < 1e-10);
end
end

function check_supports(xy, Q, left, right, bottom)
side = abs(xy(1,:) - left) < 1e-9 | abs(xy(1,:) - right) < 1e-9;
base = abs(xy(2,:) - bottom) < 1e-9;
assert(isequal(~Q(1,:), side | base));
assert(isequal(~Q(2,:), base));
end
