function [U, t_hist, omega_hist, U_max_hist] = LL_indirect_continuation( ...
    d_omega_ini, slope_tol, step_max, omega_max, ...
    it_newt_max, it_damp_max, tol, r_min, K_elast, U_elast, Q, f, ...
    constitutive_matrix_builder, linear_system_solver)
%--------------------------------------------------------------------------
% LL_indirect_continuation solves a limit load problem by an indirect 
% continuation technique. The control parameter "omega" (representing the
% work of external forces) is increased adaptively, and for each omega we 
% solve the nonlinear system:
%
%       F(U) = t * f,    and    f' * U = omega
%
% where U is the displacement vector, and t is the load parameter whose
% limit value t* is unknown. As omega → +∞, t → t*.
%
% The increment d_omega may be increased/decreased adaptively based on 
% convergence success/failure and the observed increments in t.
%
% INPUT ARGUMENTS:
%   d_omega_ini - Initial increment of omega.
%   slope_tol   - Stop when |(delta t / delta omega) * omega / t| falls
%                 below this value. Set to zero to disable plateau detection.
%   step_max    - Maximum history length, including the unloaded state.
%   omega_max   - Maximum value of the control parameter omega.
%   it_newt_max - Maximum number of Newton iterations per step.
%   it_damp_max - Maximum number of damping steps for each Newton iteration.
%   tol         - Tolerance for stopping Newton's method.
%   r_min       - Basic regularization parameter for the stiffness matrix.
%   K_elast     - Elastic stiffness matrix.
%   U_elast     - Elastic predictor scaled to the initial work d_omega_ini.
%   Q           - Logical mask of free displacement components.
%   f           - External load vector.
%   constitutive_matrix_builder - Object to build the constitutive force vector 
%                                 and tangent operator.
%   linear_system_solver - Linear solver object (with deflation capability).
%
% OUTPUT:
%   U          - Final displacement field at the last converged omega.
%   t_hist     - History of the load parameter t for each successful step.
%   omega_hist - History of the control parameter omega for each successful step.
%   U_max_hist - History of the maximum displacement per step.
%
%--------------------------------------------------------------------------

% Pre-allocate history arrays for speed.
omega_hist  = zeros(1, step_max);
t_hist      = zeros(1, step_max);
U_max_hist  = zeros(1, step_max);

% Initialization of continuation parameters.
omega       = 0;              % Current control parameter.
omega_old   = 0;              % Previous value of omega.
d_omega     = d_omega_ini;    % Current increment of omega.
t           = 0;              % Current load parameter.
U           = zeros(size(U_elast));  % The initial history entry is (omega,t) = (0,0).
U_old       = U;              % Previous displacement.

% For limiting repeated halving of d_omega.
n_omega     = 0;              % Number of consecutive reductions in d_omega.
n_omega_max = 5;              % Maximum number of reductions allowed.

% Start counting the continuation steps.
step = 1;

% Main continuation loop.
while step < step_max
    
    fprintf('\nStep = %d\n', step+1);
    
    % Try to increase the control parameter by d_omega.
    omega_it = omega + d_omega;
    if omega_it > omega_max
        % Do not exceed the specified maximum.
        omega_it = omega_max;
        d_omega  = omega_it - omega; 
    end

    if omega_it <= omega
        disp('Cannot increase omega further.');
        break;
    end

    % Keep the predictor at the requested work, even if the first step
    % was clipped by omega_max or halved after a failed Newton solve.
    if step == 1
        U_ini = (omega_it / d_omega_ini) * U_elast;
    else
        U_ini = d_omega * (U - U_old) / (omega - omega_old) + U; 
    end

    %----------------------------------------------------------------------
    %   Call Newton's method (with damping, regularization, etc.)
    %   to attempt solving for U_it and t_it given the new omega_it.
    %   "flag == 0" indicates success; "flag == 1" indicates failure.
    %----------------------------------------------------------------------
    [U_it, t_it, flag, newton_its] = NEWTON.newton_ind_LL( ...
        U_ini, t, omega_it, ...
        it_newt_max, it_damp_max, tol, r_min, K_elast, Q, f, ...
        constitutive_matrix_builder, linear_system_solver.copy());
    
    % Check convergence of the Newton solver.
    if flag == 1  % Solver was not successful.
        d_omega = d_omega / 2;
        n_omega = n_omega + 1;
    else
        % Solver was successful: update solution and continuation parameters.
        step       = step + 1;
        U_old      = U;
        U          = U_it;
        linear_system_solver.expand_deflation_basis(U(Q));
        omega_old  = omega;
        omega      = omega_it;
        
        d_t        = t_it - t;
        t          = t_it;
        n_omega    = 0;  % Reset consecutive reduction counter.

        % Store history.
        omega_hist(step) = omega;
        t_hist(step)     = t;
        
        % Compute maximum nodal displacement for monitoring.
        U_total = sqrt(sum(U.^2));
        U_max   = max(U_total);
        U_max_hist(step) = U_max;
        
        % Project equilibrium onto the accepted displacement increment.
        % A gap between t_check and t reveals residual work along this step.
        V = U(Q) - U_old(Q);
        work = f(Q)' * V;
        t_check = NaN;
        if work > eps * norm(f(Q)) * norm(V)
            F = constitutive_matrix_builder.build_F_reduced(U);
            t_check = (F(Q)' * V) / work;
        end

        % A small step after a Newton retry need not indicate a plateau.
        % The relative slope is one for a linear response through the origin.
        slope = NaN;
        if t > 0
            slope = (d_t / (omega - omega_old)) * (omega / t);
        end
        fprintf(['  accepted: t=%.10g, d_t=%.6g, omega=%.10g, d_omega=%.6g, ', ...
                 'U_max=%.6g, slope=%.6g, t_check=%.10g\n'], ...
                 t, d_t, omega, d_omega, U_max, slope, t_check);

        if abs(slope) < slope_tol
            disp('The load factor has levelled off.');
            break;
        end

        % Criterion for the change of d_omega.
        if (newton_its < 20) && (step > 2) && ...
           ((t_hist(step) - t_hist(step-1)) < 0.9 * (t_hist(step-1) - t_hist(step-2)))
            d_omega = 2 * d_omega;
        end
    end
    
    % Stopping criteria.
    if n_omega >= n_omega_max
        disp('It is impossible to increase omega further (max reductions reached).');
        break;
    end
    if omega >= omega_max
        disp('Maximum work reached. The last factor is for this work.');
        break;
    end
    if step >= step_max
        disp('State limit reached before the plateau or maximum work.');
        break;
    end

end % while

% Clip the output arrays to the actual number of successful steps.
t_hist     = t_hist(1:step);
omega_hist = omega_hist(1:step);
U_max_hist = U_max_hist(1:step);

end % function
