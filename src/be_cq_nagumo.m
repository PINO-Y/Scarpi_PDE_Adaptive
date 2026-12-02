function out = be_cq_nagumo(name, w, u0, K2, kappa, rho, reaction_a, ...
    l2_weight, h, N, newton_opts, cmpinfo)
%BE_CQ_NAGUMO Integrate with BE-CQ and Newton--GMRES.
% Supply the spatial symbol, model parameters, tolerances and SOE plan.
% An empty plan uses full history.

if nargin < 12
    cmpinfo = [];
end

if ~isempty(cmpinfo) && strcmp(cmpinfo.method, 'single_tail')
    out = run_pde_single_tail_solver(name, w, u0, K2, kappa, rho, reaction_a, ...
        l2_weight, h, N, newton_opts, cmpinfo);
    return;
end

nx_space = numel(u0);
w0 = w(1);
precond_den = 1 + w0*kappa*K2;
if isempty(cmpinfo)
    U = zeros(nx_space, N+1);
    FU = zeros(nx_space, N+1);
    PhiHist = [];
    step_residual = zeros(N, 1);
    newton_iterations = zeros(N, 1);
    gmres_iterations = zeros(N, 1);
    newton_diagnostics = initialize_newton_diagnostics(N);
    U(:,1) = u0;
    FU(:,1) = allen_cahn_rhs(u0, K2, kappa, rho, reaction_a);

    t_start = tic;
    for n = 1:N
        Phi = u0 + FU(:, n:-1:1) * w(2:n+1);

        [U(:,n+1), FU(:,n+1), step_residual(n), ...
            newton_iterations(n), gmres_iterations(n), step_diagnostics] = ...
            solve_current_step_newton_gmres( ...
            Phi, U(:,n), FU(:,n), n, w0, K2, kappa, rho, reaction_a, ...
            precond_den, l2_weight, newton_opts);
        newton_diagnostics = record_newton_diagnostics( ...
            newton_diagnostics, n, step_diagnostics);
        check_finite_step(name, n, U(:,n+1), FU(:,n+1));
    end
    cpu_total = toc(t_start);
else
    [U, FU, PhiHist, step_residual, newton_iterations, ...
        gmres_iterations, newton_diagnostics, cpu_total] = ...
        run_pde_soe_solver(w, u0, K2, kappa, rho, reaction_a, ...
        N, precond_den, l2_weight, newton_opts, cmpinfo);
end

out = struct();
out.name = name;
out.t = (0:N).' * h;
out.U = U;
out.FU = FU;
out.PhiHist = PhiHist;
out.w = w;
out.u0 = u0;
out.cpu_total = cpu_total;
out.step_residual = step_residual;
out.newton_iterations = newton_iterations;
out.gmres_iterations = gmres_iterations;
out.newton_diagnostics = newton_diagnostics;

end

function [U, FU, PhiHist, step_residual, newton_iterations, ...
    gmres_iterations, newton_diagnostics, cpu_total] = ...
    run_pde_soe_solver(w, u0, K2, kappa, rho, reaction_a, ...
    N, precond_den, l2_weight, newton_opts, cmpinfo)

nx_space = numel(u0);
w0 = w(1);
Ms = cmpinfo.Ms;

U = zeros(nx_space, N+1);
FU = zeros(nx_space, N+2);
PhiHist = [];
step_residual = zeros(N, 1);
newton_iterations = zeros(N, 1);
gmres_iterations = zeros(N, 1);
newton_diagnostics = initialize_newton_diagnostics(N);

U(:,1) = u0;
FU(:,1) = allen_cahn_rhs(u0, K2, kappa, rho, reaction_a);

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
cmp_state = zeros(nx_space, cmp_rank_sum);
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

t_start = tic;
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

    [U(:,n+1), FU(:,n+1), step_residual(n), ...
        newton_iterations(n), gmres_iterations(n), step_diagnostics] = ...
        solve_current_step_newton_gmres( ...
        Phi, U(:,n), FU(:,n), n, w0, K2, kappa, rho, reaction_a, ...
        precond_den, l2_weight, newton_opts);
    newton_diagnostics = record_newton_diagnostics( ...
        newton_diagnostics, n, step_diagnostics);
    check_finite_step('BE-SOE', n, U(:,n+1), FU(:,n+1));
end
cpu_total = toc(t_start);
FU(:,zero_history_column) = [];

end

function out = run_pde_single_tail_solver( ...
    name, w, u0, K2, kappa, rho, reaction_a, l2_weight, ...
    h, N, newton_opts, cmpinfo_single)

nx_space = numel(u0);
w0 = w(1);
precond_den = 1 + w0*kappa*K2;
M0 = cmpinfo_single.M0;
a = cmpinfo_single.fit.a(:);
z = cmpinfo_single.fit.z(:).';
R = numel(a);

U = zeros(nx_space, N+1);
FU = zeros(nx_space, N+1);
step_residual = zeros(N, 1);
newton_iterations = zeros(N, 1);
gmres_iterations = zeros(N, 1);
newton_diagnostics = initialize_newton_diagnostics(N);
qTail = zeros(nx_space, R);
U(:,1) = u0;
FU(:,1) = allen_cahn_rhs(u0, K2, kappa, rho, reaction_a);

t_start = tic;
for n = 1:N
    L = min(n, M0);
    if L > 0
        shortPart = FU(:,n:-1:n-L+1)*w(2:L+1);
    else
        shortPart = zeros(nx_space, 1);
    end

    if n > M0 && R > 0
        Fdelay = FU(:,n-M0);
        qTail = bsxfun(@times, qTail, z) + Fdelay*z;
        tailPart = qTail*a;
    else
        tailPart = zeros(nx_space, 1);
    end

    Phi = u0 + shortPart + tailPart;
    [U(:,n+1), FU(:,n+1), step_residual(n), ...
        newton_iterations(n), gmres_iterations(n), step_diagnostics] = ...
        solve_current_step_newton_gmres( ...
        Phi, U(:,n), FU(:,n), n, w0, K2, kappa, rho, reaction_a, ...
        precond_den, l2_weight, newton_opts);
    newton_diagnostics = record_newton_diagnostics( ...
        newton_diagnostics, n, step_diagnostics);
    check_finite_step(name, n, U(:,n+1), FU(:,n+1));
end
cpu_total = toc(t_start);

out = struct();
out.name = name;
out.t = (0:N).'*h;
out.U = U;
out.FU = FU;
out.PhiHist = [];
out.w = w;
out.u0 = u0;
out.cpu_total = cpu_total;
out.step_residual = step_residual;
out.newton_iterations = newton_iterations;
out.gmres_iterations = gmres_iterations;
out.newton_diagnostics = newton_diagnostics;

end

function [unew, fnew, residual, newton_count, gmres_count, diagnostics] = ...
    solve_current_step_newton_gmres( ...
    Phi, uold, fold, n, w0, K2, kappa, rho, reaction_a, precond_den, ...
    l2_weight, opts)

unew = uold(:);
fold = fold(:);
G = unew - Phi - w0*fold;
residual = discrete_l2_norm(G, l2_weight);
tol = opts.atol + opts.rtol*max(1, discrete_l2_norm(Phi, l2_weight));
previous_residual = NaN;
newton_count = 0;
gmres_count = 0;
reaction_scale = w0*rho;
reaction_current = reaction_term(reshape(unew, size(K2)), reaction_a);
shift_sum = 0;
shift_count = 0;
shift_fallbacks = 0;
fft_pairs = 0;
gmres_operator_calls = 0;
armijo_trials = 0;
active_derivative = zeros(size(unew));
active_shift = 0;
active_den = precond_den;

if residual <= tol
    [fnew, G] = refresh_pde_current_residual( ...
        unew, Phi, w0, K2, kappa, rho, reaction_a);
    fft_pairs = fft_pairs + 1;
    residual = discrete_l2_norm(G, l2_weight);
    if residual <= tol
        diagnostics = collect_diagnostics();
        return;
    end
end

for k = 1:opts.max_newton
    if k == 1
        eta = opts.eta_max;
    else
        eta = min(opts.eta_max, max(opts.eta_min, ...
            opts.eta_gamma*(residual/previous_residual)^2));
    end
    eta = max(eta, min(opts.eta_max, ...
        opts.linear_tol_factor*tol/residual));

    active_derivative = reaction_derivative( ...
        reshape(unew, size(K2)), reaction_a);
    active_derivative = active_derivative(:);
    active_shift = 0.5*(min(active_derivative) + max(active_derivative));
    active_den = precond_den - reaction_scale*active_shift;
    if ~(isfinite(active_shift) && all(isfinite(active_den(:))) ...
            && all(active_den(:) > 0))
        active_shift = 0;
        active_den = precond_den;
        shift_fallbacks = shift_fallbacks + 1;
    end
    shift_sum = shift_sum + active_shift;
    shift_count = shift_count + 1;

    restart = min(opts.gmres_restart, numel(unew));
    gmres_maxit = gmres_maxit_argument( ...
        numel(unew), restart, opts.gmres_max_iterations);
    [y, flag, ~, iter] = gmres( ...
        @apply_reaction_shifted_operator, -G, restart, eta, gmres_maxit);
    gmres_count = gmres_count + gmres_iteration_count(iter, restart);
    step = pde_diffusion_preconditioner(y, active_den);
    fft_pairs = fft_pairs + 1;
    jacobian_step = y - reaction_scale* ...
        (active_derivative - active_shift).*step;
    linear_residual = discrete_l2_norm(jacobian_step + G, l2_weight);
    if flag ~= 0 && linear_residual > eta*residual*(1 + 100*eps)
        error(['GMRES failed at time step %d, Newton iteration %d: ', ...
            'flag=%d, nonlinear residual=%.6e, requested eta=%.3e, ', ...
            'linear residual=%.6e.'], ...
            n, k, flag, residual, eta, linear_residual);
    end

    merit = 0.5*residual^2;
    slope = l2_weight*real(G'*jacobian_step);
    if ~(isfinite(slope) && slope < 0)
        error('Newton direction is not a descent direction at time step %d.', n);
    end

    lambda = 1;
    accepted = false;
    q_step = y + reaction_scale*active_shift*step;
    for bt = 0:opts.max_backtrack
        armijo_trials = armijo_trials + 1;
        trial = unew + lambda*step;
        trial_reaction = reaction_term( ...
            reshape(trial, size(K2)), reaction_a);
        trial_G = G + lambda*q_step - reaction_scale* ...
            (trial_reaction(:) - reaction_current(:));
        trial_residual = discrete_l2_norm(trial_G, l2_weight);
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
    reaction_current = trial_reaction;
    newton_count = k;
    if residual <= tol
        [fnew, G] = refresh_pde_current_residual( ...
            unew, Phi, w0, K2, kappa, rho, reaction_a);
        fft_pairs = fft_pairs + 1;
        residual = discrete_l2_norm(G, l2_weight);
        if residual <= tol
            diagnostics = collect_diagnostics();
            return;
        end
    end
end

error('Newton iteration failed at time step %d: residual %.6e.', n, residual);

    function Jy = apply_reaction_shifted_operator(y)
        s = pde_diffusion_preconditioner(y, active_den);
        fft_pairs = fft_pairs + 1;
        gmres_operator_calls = gmres_operator_calls + 1;
        Jy = y - reaction_scale* ...
            (active_derivative - active_shift).*s;
    end

    function step_info = collect_diagnostics()
        if shift_count == 0
            shift_mean = 0;
        else
            shift_mean = shift_sum/shift_count;
        end
        step_info = struct( ...
            'reaction_shift_mean', shift_mean, ...
            'reaction_shift_fallbacks', shift_fallbacks, ...
            'gmres_operator_calls', gmres_operator_calls, ...
            'fft_pairs', fft_pairs, ...
            'armijo_trials', armijo_trials);
    end

end

function [fu, G] = refresh_pde_current_residual( ...
    u, Phi, w0, K2, kappa, rho, reaction_a)

fu = allen_cahn_rhs(u, K2, kappa, rho, reaction_a);
G = u - Phi - w0*fu;

end

function diagnostics = initialize_newton_diagnostics(N)

diagnostics = struct( ...
    'reaction_shift_mean', zeros(N, 1), ...
    'reaction_shift_fallbacks', zeros(N, 1), ...
    'gmres_operator_calls', zeros(N, 1), ...
    'fft_pairs', zeros(N, 1), ...
    'armijo_trials', zeros(N, 1));

end

function diagnostics = record_newton_diagnostics( ...
    diagnostics, n, step_diagnostics)

diagnostics.reaction_shift_mean(n) = ...
    step_diagnostics.reaction_shift_mean;
diagnostics.reaction_shift_fallbacks(n) = ...
    step_diagnostics.reaction_shift_fallbacks;
diagnostics.gmres_operator_calls(n) = ...
    step_diagnostics.gmres_operator_calls;
diagnostics.fft_pairs(n) = step_diagnostics.fft_pairs;
diagnostics.armijo_trials(n) = step_diagnostics.armijo_trials;

end

function v = pde_diffusion_preconditioner(rhs, precond_den)

R = reshape(rhs, size(precond_den));
v = real(ifft2(fft2(R) ./ precond_den));
v = v(:);

end

function dg = reaction_derivative(U, reaction_a)

dg = -3*U.^2 + 2*(1 + reaction_a)*U - reaction_a;

end

function value = discrete_l2_norm(v, l2_weight)

value = sqrt(l2_weight)*norm(v, 2);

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

function rhs = allen_cahn_rhs(u, K2, kappa, rho, reaction_a)

U = reshape(u, size(K2));
LapU = spectral_laplacian(U, K2);
G = kappa*LapU + rho*reaction_term(U, reaction_a);
rhs = G(:);

end

function g = reaction_term(U, reaction_a)

g = U.*(1 - U).*(U - reaction_a);

end

function check_finite_step(name, n, u, fu)

if all(isfinite(u)) && all(isfinite(fu))
    return;
end

error('%s produced NaN/Inf at time step %d.', name, n);

end

function LapU = spectral_laplacian(U, K2)

LapU = real(ifft2(-K2 .* fft2(U)));

end

