function Q = displacement_mask_2D(coord)
% Free displacement components for a fixed base and vertical roller sides.
% Allow for coordinate roundoff without capturing nearby higher-order nodes.
x = coord(1,:);
y = coord(2,:);
tol = 64 * eps(max(abs(coord(:))));
on_side = (x - min(x) <= tol) | (max(x) - x <= tol);
on_base = (y - min(y) <= tol);
Q = [~on_base & ~on_side; ~on_base];
end
