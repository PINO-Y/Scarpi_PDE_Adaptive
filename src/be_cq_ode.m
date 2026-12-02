function out = be_cq_ode(name, w, u0, Fforce, ...
    reaction_fun, jacobian_action, jacobian_diagonal, ...
    h, N, newton_opts, cmpinfo)
%BE_CQ_ODE Integrate an ODE using BE-CQ and Newton--GMRES.
% CMPINFO=[] uses full history; otherwise use a Block or Single SOE plan.
% Model data, solver tolerances and compression plans are supplied by the caller.

if nargin < 11
    cmpinfo = [];
end

if ~isempty(cmpinfo) && strcmp(cmpinfo.method, 'single_tail')
    out = run_ode_single_tail_solver(name, w, u0, Fforce, ...
        reaction_fun, jacobian_action, jacobian_diagonal, ...
        h, N, newton_opts, cmpinfo);
    return;
end

u0 = u0(:);
nx = numel(u0);
w0 = w(1);

if isempty(cmpinfo)
    U = zeros(nx, N+1);
    FU = zeros(nx, N+1);
    PhiHist = zeros(nx, N);
    step_residual = zeros(N, 1);
    newton_iterations = zeros(N, 1);
    gmres_iterations = zeros(N, 1);
    U(:,1) = u0;
    FU(:,1) = reaction_fun(u0, Fforce(:,1));

    solve_tic = tic;
    for n = 1:N
        Phi = u0 + FU(:,n:-1:1)*w(2:n+1);
        PhiHist(:,n) = Phi;
        [U(:,n+1), step_residual(n), newton_iterations(n), ...
            gmres_iterations(n)] = solve_ode_current_newton_gmres( ...
            Phi, U(:,n), n, w0, Fforce(:,n+1), reaction_fun, ...
            jacobian_action, jacobian_diagonal, newton_opts);
        FU(:,n+1) = reaction_fun(U(:,n+1), Fforce(:,n+1));
        check_finite_step(name, n, U(:,n+1), FU(:,n+1));
    end
    cpu_total = toc(solve_tic);
else
    [U, FU, PhiHist, step_residual, newton_iterations, ...
        gmres_iterations, cpu_total] = ...
        run_ode_soe_solver(name, w, u0, Fforce, reaction_fun, jacobian_action, ...
        jacobian_diagonal, N, newton_opts, cmpinfo);
end

out = struct();
out.name = name;
out.t = (0:N).'*h;
out.U = U;
out.Fforce = Fforce;
out.FU = FU;
out.PhiHist = PhiHist;
out.w = w;
out.u0 = u0;
out.cpu_total = cpu_total;
out.step_residual = step_residual;
out.newton_iterations = newton_iterations;
out.gmres_iterations = gmres_iterations;

end

function [U, FU, PhiHist, step_residual, newton_iterations, ...
    gmres_iterations, cpu_total] = ...
    run_ode_soe_solver(name, w, u0, Fforce, reaction_fun, jacobian_action, ...
    jacobian_diagonal, N, newton_opts, cmpinfo)

nx = numel(u0);
w0 = w(1);
Ms = cmpinfo.Ms;
U = zeros(nx, N+1);
FU = zeros(nx, N+2);
PhiHist = [];
step_residual = zeros(N, 1);
newton_iterations = zeros(N, 1);
gmres_iterations = zeros(N, 1);
U(:,1) = u0;
FU(:,1) = reaction_fun(u0, Fforce(:,1));

blocks_cmp = cmpinfo.blocks_cmp;
blocks_exact = cmpinfo.blocks_exact;
num_cmp_blocks = numel(blocks_cmp);
cmp_L = [blocks_cmp.L];
cmp_U = [blocks_cmp.U];
cmp_rank = [blocks_cmp.R];
cmp_offsets = cumsum([1, cmp_rank]);
cmp_offsets(end) = [];
cmp_rank_sum = sum(cmp_rank);
cmp_a = zeros(cmp_rank_sum, 1);
cmp_z = zeros(cmp_rank_sum, 1);
cmp_zL = zeros(cmp_rank_sum, 1);
cmp_zU1 = zeros(cmp_rank_sum, 1);
for j = 1:num_cmp_blocks
    idx = cmp_offsets(j):(cmp_offsets(j) + cmp_rank(j) - 1);
    cmp_a(idx) = blocks_cmp(j).a(:);
    cmp_z(idx) = blocks_cmp(j).z(:);
    cmp_zL(idx) = blocks_cmp(j).zL(:);
    cmp_zU1(idx) = blocks_cmp(j).zU1(:);
end
cmp_state = zeros(nx, cmp_rank_sum);
if num_cmp_blocks > 0
    rank_owner = repelem(1:num_cmp_blocks, cmp_rank);
    rank_index = 1:cmp_rank_sum;
    boundary_map = sparse( ...
        [rank_owner, num_cmp_blocks + rank_owner], ...
        [rank_index, rank_index], ...
        [cmp_zL.', -cmp_zU1.'], ...
        2*num_cmp_blocks, cmp_rank_sum);
else
    boundary_map = sparse(0, 0);
end

num_exact_blocks = numel(blocks_exact);
exact_L = [blocks_exact.L];
exact_U = [blocks_exact.U];
num_exact_terms = sum(exact_U - exact_L + 1);
direct_lags = zeros(1, Ms + num_exact_terms);
direct_lags(1:Ms) = 1:Ms;
next_direct = Ms;
for j = 1:num_exact_blocks
    block_width = exact_U(j) - exact_L(j) + 1;
    idx = next_direct + (1:block_width);
    direct_lags(idx) = exact_L(j):exact_U(j);
    next_direct = next_direct + block_width;
end
direct_weights = w(direct_lags + 1);
direct_count_by_step = zeros(1, N);
direct_count_by_step(direct_lags) = 1;
direct_count_by_step = cumsum(direct_count_by_step);
zero_history_column = N + 2;

solve_tic = tic;
for n = 1:N
    num_direct = direct_count_by_step(n);
    active_lags = direct_lags(1:num_direct);
    directPart = FU(:,n-active_lags+1)*direct_weights(1:num_direct);

    fin_columns = n - cmp_L + 1;
    fin_columns(fin_columns < 1) = zero_history_column;
    fout_columns = n - cmp_U;
    fout_columns(fout_columns < 1) = zero_history_column;
    boundary_values = FU(:,[fin_columns, fout_columns]);
    cmp_state = bsxfun(@times, cmp_state, cmp_z.') ...
        + boundary_values*boundary_map;
    cmpPart = cmp_state*cmp_a;

    Phi = u0 + directPart + cmpPart;
    [U(:,n+1), step_residual(n), newton_iterations(n), ...
        gmres_iterations(n)] = solve_ode_current_newton_gmres( ...
        Phi, U(:,n), n, w0, Fforce(:,n+1), reaction_fun, ...
        jacobian_action, jacobian_diagonal, newton_opts);
    FU(:,n+1) = reaction_fun(U(:,n+1), Fforce(:,n+1));
    check_finite_step(name, n, U(:,n+1), FU(:,n+1));
end
cpu_total = toc(solve_tic);
FU(:,zero_history_column) = [];

end

function out = run_ode_single_tail_solver( ...
    name, w, u0, Fforce, reaction_fun, jacobian_action, ...
    jacobian_diagonal, h, N, newton_opts, cmpinfo_single)

u0 = u0(:);
nx = numel(u0);
w0 = w(1);
M0 = cmpinfo_single.M0;
a = cmpinfo_single.fit.a(:);
z = cmpinfo_single.fit.z(:).';
R = numel(a);

U = zeros(nx, N+1);
FU = zeros(nx, N+1);
PhiHist = zeros(nx, N);
step_residual = zeros(N, 1);
newton_iterations = zeros(N, 1);
gmres_iterations = zeros(N, 1);
qTail = zeros(nx, R);
U(:,1) = u0;
FU(:,1) = reaction_fun(u0, Fforce(:,1));

solve_tic = tic;
for n = 1:N
    L = min(n, M0);
    if L > 0
        shortPart = FU(:,n:-1:n-L+1)*w(2:L+1);
    else
        shortPart = zeros(nx, 1);
    end

    if n > M0 && R > 0
        Fdelay = FU(:,n-M0);
        qTail = bsxfun(@times, qTail, z) + Fdelay*z;
        tailPart = qTail*a;
    else
        tailPart = zeros(nx, 1);
    end

    Phi = u0 + shortPart + tailPart;
    PhiHist(:,n) = Phi;
    [U(:,n+1), step_residual(n), newton_iterations(n), ...
        gmres_iterations(n)] = solve_ode_current_newton_gmres( ...
        Phi, U(:,n), n, w0, Fforce(:,n+1), reaction_fun, ...
        jacobian_action, jacobian_diagonal, newton_opts);
    FU(:,n+1) = reaction_fun(U(:,n+1), Fforce(:,n+1));
    check_finite_step(name, n, U(:,n+1), FU(:,n+1));
end
cpu_total = toc(solve_tic);

out = struct();
out.name = name;
out.t = (0:N).'*h;
out.U = U;
out.Fforce = Fforce;
out.FU = FU;
out.PhiHist = PhiHist;
out.w = w;
out.u0 = u0;
out.cpu_total = cpu_total;
out.step_residual = step_residual;
out.newton_iterations = newton_iterations;
out.gmres_iterations = gmres_iterations;

end

function [unew, residual, newton_count, gmres_count] = ...
    solve_ode_current_newton_gmres( ...
    Phi, uold, n, w0, fcur, reaction_fun, jacobian_action, ...
    jacobian_diagonal, opts)

unew = uold(:);
G = ode_current_residual(unew, Phi, w0, fcur, reaction_fun);
residual = norm(G, 2);
tol = opts.atol + opts.rtol*max(1, norm(Phi, 2));
previous_residual = NaN;
newton_count = 0;
gmres_count = 0;

for k = 1:opts.max_newton
    if residual <= tol
        return;
    end
    if k == 1
        eta = opts.eta_max;
    else
        eta = min(opts.eta_max, max(opts.eta_min, ...
            opts.eta_gamma*(residual/previous_residual)^2));
    end
    eta = max(eta, min(opts.eta_max, ...
        opts.linear_tol_factor*tol/residual));

    % The manufactured Jacobian is diagonal.  Taking its diagonal as the
    % frozen reaction operator makes the right-preconditioned Jacobian the
    % identity, which is the finite-dimensional specialization of the
    % reaction-aware operator-reuse preconditioner used by the PDE tests.
    reaction_jacobian_diagonal = jacobian_diagonal(unew);
    precond_den = 1 - w0*reaction_jacobian_diagonal;
    precond_scale = max(1, max(abs(precond_den)));
    if any(~isfinite(precond_den)) ...
            || any(abs(precond_den) <= 100*eps(precond_scale))
        error('Reaction-aware preconditioner is singular at time step %d.', n);
    end
    apply_pinv = @(v) v ./ precond_den;
    right_operator = @(y) y;
    restart = min(opts.gmres_restart, numel(unew));
    gmres_maxit = gmres_maxit_argument( ...
        numel(unew), restart, opts.gmres_max_iterations);
    [y, flag, ~, iter] = gmres( ...
        right_operator, -G, restart, eta, gmres_maxit);
    gmres_count = gmres_count + gmres_iteration_count(iter, restart);
    step = apply_pinv(y);
    % One true action certifies the reused operator identity; it is outside
    % the Krylov products and costs only a diagonal vector operation here.
    jacobian_step = step - w0*jacobian_action(unew, step);
    linear_residual = norm(jacobian_step + G, 2);
    if ~isfinite(linear_residual) ...
            || linear_residual > eta*residual*(1 + 100*eps)
        error(['GMRES failed at time step %d, Newton iteration %d: ', ...
            'flag=%d, nonlinear residual=%.6e, requested eta=%.3e, ', ...
            'linear residual=%.6e.'], ...
            n, k, flag, residual, eta, linear_residual);
    end

    merit = 0.5*residual^2;
    slope = real(G'*jacobian_step);
    if ~(isfinite(slope) && slope < 0)
        error('Newton direction is not a descent direction at time step %d.', n);
    end

    lambda = 1;
    accepted = false;
    reaction_current = reaction_fun(unew, fcur);
    for bt = 0:opts.max_backtrack
        trial = unew + lambda*step;
        trial_reaction = reaction_fun(trial, fcur);
        trial_G = G + lambda*step ...
            - w0*(trial_reaction - reaction_current);
        trial_residual = norm(trial_G, 2);
        if 0.5*trial_residual^2 <= merit + opts.armijo_c1*lambda*slope
            accepted = true;
            break;
        end
        lambda = opts.backtrack_factor*lambda;
    end
    if ~accepted
        error('Armijo backtracking failed at time step %d.', n);
    end

    previous_residual = residual;
    unew = trial;
    G = trial_G;
    residual = trial_residual;
    newton_count = k;
    if residual <= tol
        G = ode_current_residual(unew, Phi, w0, fcur, reaction_fun);
        residual = norm(G, 2);
        if residual <= tol
            return;
        end
    end
end

error('Newton iteration failed at time step %d: residual %.6e.', n, residual);

end

function G = ode_current_residual(u, Phi, w0, fcur, reaction_fun)

G = u - Phi - w0*reaction_fun(u, fcur);

end

function check_finite_step(name, n, u, fu)

if ~all(isfinite(u)) || ~all(isfinite(fu))
    error('%s produced NaN/Inf at time step %d.', name, n);
end

end

function maxit = gmres_maxit_argument(n, restart, max_iterations)

if restart >= n
    maxit = min(n, max_iterations);
else
    maxit = max(1, ceil(max_iterations/restart));
end

end

function count = gmres_iteration_count(iter, restart)

if numel(iter) == 2
    count = (iter(1) - 1)*restart + iter(2);
else
    count = iter;
end

end

