function test_LL_continuation()
% Two independent unit shear modes, with unit shear modulus and cohesion.
% With zero friction the shear stress is min(displacement, 1) in each mode.
if exist('OCTAVE_VERSION', 'builtin')
    pkg load sparsersb
end
B = sparse([3 6], [1 3], [1 1], 6, 4);
one = ones(1,2);
builder = CONSTITUTIVE_PROBLEM.CONSTITUTIVE(B, one, 0*one, 0*one, 'B', ...
    one, (5/3)*one, one, [1 1], 3, 2, 2);
builder.reduction(1);
solver = LINEAR_SOLVERS.DIRECT_BACKSLASH();
Q = logical([1 1; 0 0]);
K = B' * B;
U_ini = 0.25 * Q;

% Changing the load scale changes delta t but leaves the relative slope
% unchanged. Even increments below 1e-3 must continue until the plateau.
for scale = [1 1000]
    f = scale * Q;
    omega_ini = f(Q)' * U_ini(Q);
    [U, t, omega] = CONTINUATION.LL_indirect_continuation( ...
        omega_ini, 5e-3, 20, 10 * scale, 10, 10, 1e-6, 1e-4, ...
        K, U_ini, Q, f, builder, solver);
    assert(isequal(omega / scale, 0:0.5:2.5));
    assert(norm(scale * t - [0 0.25 0.5 0.75 1 1], inf) < 1e-10);
    assert(norm(U - 1.25 * Q, inf) < 1e-10);
end
% The first increment can be clipped before any state has been accepted.
[U, t, omega] = CONTINUATION.LL_indirect_continuation( ...
    0.5, 5e-3, 10, 0.125, 10, 10, 1e-6, 1e-4, ...
    K, U_ini, Q, double(Q), builder, solver);
assert(isequal(omega, [0 0.125]));
assert(abs(t(end) - 0.0625) < 1e-10);
assert(norm(U - 0.0625 * Q, inf) < 1e-10);
% With the slope test disabled, pass the first flat step and reach the cap.
[~, t, omega] = CONTINUATION.LL_indirect_continuation( ...
    0.5, 0, 10, 3.25, 10, 10, 1e-6, 1e-4, ...
    K, U_ini, Q, double(Q), builder, solver);
assert(omega(end) == 3.25 && abs(t(end) - 1) < 1e-10);
disp('LL continuation checks passed.');
end
