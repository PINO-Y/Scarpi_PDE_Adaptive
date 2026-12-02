function out = be_cq_fhn(name, w, y0, K2, params, l2_weight, ...
    h, N, newton_opts, cmpinfo)
% BE_CQ_FHN Integrate with BE-CQ and Newton--GMRES.
% Supply the spatial symbol, model parameters, tolerances and SOE plan.

if nargin < 10
    cmpinfo = [];
end

if ~isempty(cmpinfo) && strcmp(cmpinfo.method, 'single_tail')
    out = run_fhn_single_tail_solver(name, w, y0, K2, params, l2_weight, ...
        h, N, newton_opts, cmpinfo);
    return;
end

nx_space = numel(y0);
w0 = w(1);
precond_den_u = 1 + w0*params.Du*K2;
precond_den_v = 1 + w0*params.Dv*K2;
if isempty(cmpinfo)
    U = zeros(nx_space, N+1);
    FU = zeros(nx_space, N+1);
    PhiHist = [];
    step_residual = zeros(N, 1);
    newton_iterations = zeros(N, 1);
    gmres_iterations = zeros(N, 1);
    U(:,1) = y0;
    FU(:,1) = fhn_rhs(y0, K2, params);

    t_start = tic;
    for n = 1:N
        Phi = y0 + FU(:, n:-1:1) * w(2:n+1);

        [U(:,n+1), FU(:,n+1), step_residual(n), ...
            newton_iterations(n), gmres_iterations(n)] = ...
            solve_current_step_newton_gmres( ...
            Phi, U(:,n), FU(:,n), n, w0, K2, params, ...
            precond_den_u, precond_den_v, l2_weight, newton_opts);

        check_finite_step(name, n, U(:,n+1), FU(:,n+1));
    end
    cpu_total = toc(t_start);
else
    [U, FU, PhiHist, step_residual, newton_iterations, ...
        gmres_iterations, cpu_total] = ...
        run_fhn_soe_solver(w, y0, K2, params, N, ...
        precond_den_u, precond_den_v, l2_weight, newton_opts, cmpinfo);
end

out = struct();
out.name = name;
out.t = (0:N).' * h;
out.U = U;
out.FU = FU;
out.PhiHist = PhiHist;
out.w = w;
out.u0 = y0;
out.cpu_total = cpu_total;
out.step_residual = step_residual;
out.newton_iterations = newton_iterations;
out.gmres_iterations = gmres_iterations;

end

function [U, FU, PhiHist, step_residual, newton_iterations, ...
    gmres_iterations, cpu_total] = ...
    run_fhn_soe_solver(w, y0, K2, params, N, ...
    precond_den_u, precond_den_v, l2_weight, newton_opts, cmpinfo)

nx_space = numel(y0);
w0 = w(1);
Ms = cmpinfo.Ms;

U = zeros(nx_space, N+1);
FU = zeros(nx_space, N+2);
PhiHist = [];
step_residual = zeros(N, 1);
newton_iterations = zeros(N, 1);
gmres_iterations = zeros(N, 1);

U(:,1) = y0;
FU(:,1) = fhn_rhs(y0, K2, params);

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

    Phi = y0 + directPart + cmpPart;

    [U(:,n+1), FU(:,n+1), step_residual(n), ...
        newton_iterations(n), gmres_iterations(n)] = ...
        solve_current_step_newton_gmres( ...
        Phi, U(:,n), FU(:,n), n, w0, K2, params, ...
        precond_den_u, precond_den_v, l2_weight, newton_opts);

    check_finite_step('BE-SOE', n, U(:,n+1), FU(:,n+1));
end
cpu_total = toc(t_start);
FU(:,zero_history_column) = [];

end

function out = run_fhn_single_tail_solver( ...
    name, w, y0, K2, params, l2_weight, h, N, ...
    newton_opts, cmpinfo_single)

nx_space = numel(y0);
w0 = w(1);
precond_den_u = 1 + w0*params.Du*K2;
precond_den_v = 1 + w0*params.Dv*K2;
M0 = cmpinfo_single.M0;
a = cmpinfo_single.fit.a(:);
z = cmpinfo_single.fit.z(:).';
R = numel(a);

U = zeros(nx_space, N+1);
FU = zeros(nx_space, N+1);
step_residual = zeros(N, 1);
newton_iterations = zeros(N, 1);
gmres_iterations = zeros(N, 1);
qTail = zeros(nx_space, R);
U(:,1) = y0;
FU(:,1) = fhn_rhs(y0, K2, params);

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

    Phi = y0 + shortPart + tailPart;
    [U(:,n+1), FU(:,n+1), step_residual(n), ...
        newton_iterations(n), gmres_iterations(n)] = ...
        solve_current_step_newton_gmres( ...
        Phi, U(:,n), FU(:,n), n, w0, K2, params, ...
        precond_den_u, precond_den_v, l2_weight, newton_opts);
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
out.u0 = y0;
out.cpu_total = cpu_total;
out.step_residual = step_residual;
out.newton_iterations = newton_iterations;
out.gmres_iterations = gmres_iterations;

end

function [unew, Fnew, residual, newton_count, gmres_count] = ...
    solve_current_step_newton_gmres( ...
    Phi, uold, FUold, n, w0, K2, params, precond_den_u, ...
    precond_den_v, l2_weight, opts)

unew = uold(:);
Fnew = FUold(:);
G = unew - Phi - w0*Fnew;
residual = discrete_l2_norm(G, l2_weight);
tol = opts.atol + opts.rtol*max(1, discrete_l2_norm(Phi, l2_weight));
previous_residual = NaN;
newton_count = 0;
gmres_count = 0;

if residual <= tol
    [Fnew, G, residual] = fhn_refresh_current_step( ...
        unew, Phi, w0, K2, params, l2_weight);
    if residual <= tol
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

    shift = fhn_reaction_shift( ...
        unew, w0, K2, params, precond_den_u, precond_den_v, opts);
    apply_pinv = @(v) fhn_shifted_preconditioner( ...
        v, K2, precond_den_u, precond_den_v, shift);
    right_operator = @(v) fhn_right_preconditioned_action( ...
        v, w0, K2, params, precond_den_u, precond_den_v, shift);

    restart = min(opts.gmres_restart, numel(unew));
    gmres_maxit = gmres_maxit_argument( ...
        numel(unew), restart, opts.gmres_max_iterations);
    [y, flag, ~, iter] = gmres( ...
        right_operator, -G, restart, eta, gmres_maxit);
    gmres_count = gmres_count + gmres_iteration_count(iter, restart);
    step = apply_pinv(y);
    jacobian_step = fhn_shifted_jacobian_image( ...
        y, step, w0, K2, params, shift);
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

    reaction_current = fhn_reaction_vector(unew, K2, params);
    Bbar_step = fhn_reaction_shift_action(step, K2, params, shift);
    Qstep = y + w0*Bbar_step;
    lambda = 1;
    accepted = false;
    for bt = 0:opts.max_backtrack
        trial = unew + lambda*step;
        reaction_trial = fhn_reaction_vector(trial, K2, params);
        trial_G = G + lambda*Qstep ...
            - w0*(reaction_trial - reaction_current);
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
    newton_count = k;
    if residual <= tol
        [Fnew, G, residual] = fhn_refresh_current_step( ...
            unew, Phi, w0, K2, params, l2_weight);
        if residual <= tol
            return;
        end
    end
end

error('Newton iteration failed at time step %d: residual %.6e.', n, residual);

end

function [F, G, residual] = fhn_refresh_current_step( ...
    y, Phi, w0, K2, params, l2_weight)

F = fhn_rhs(y, K2, params);
G = y - Phi - w0*F;
residual = discrete_l2_norm(G, l2_weight);

end

function shift = fhn_reaction_shift( ...
    y, w0, K2, params, precond_den_u, precond_den_v, opts)

[U, ~] = split_state(y, K2);
d = -3*U.^2 + 2*(1 + params.a)*U - params.a;
dbar = 0.5*(min(d(:)) + max(d(:)));

shift = struct( ...
    'use_reaction_shift', false, ...
    'd', d, ...
    'dbar', 0, ...
    'p11', [], ...
    'p12', 0, ...
    'p21', 0, ...
    'p22', [], ...
    'det', []);
if ~opts.reaction_shift || ~isfinite(dbar)
    return;
end

p11 = precond_den_u - w0*dbar;
p12 = w0;
p21 = -w0*params.epsilon*params.beta;
p22 = precond_den_v + w0*params.epsilon*params.gamma;
detP = p11.*p22 - p12*p21;
det_scale = abs(p11.*p22) + abs(p12*p21);
det_ok = all(isfinite(detP(:))) && all(abs(detP(:)) > ...
    opts.preconditioner_det_tol*max(1, det_scale(:)));
if ~det_ok
    return;
end

shift.use_reaction_shift = true;
shift.dbar = dbar;
shift.p11 = p11;
shift.p12 = p12;
shift.p21 = p21;
shift.p22 = p22;
shift.det = detP;

end

function v = fhn_right_preconditioned_action( ...
    rhs, w0, K2, params, precond_den_u, precond_den_v, shift)

step = fhn_shifted_preconditioner( ...
    rhs, K2, precond_den_u, precond_den_v, shift);
v = fhn_shifted_jacobian_image(rhs, step, w0, K2, params, shift);

end

function Jv = fhn_shifted_jacobian_image( ...
    preconditioned_rhs, v, w0, K2, params, shift)

[Vu, Vv] = split_state(v, K2);
BVu = shift.d.*Vu - Vv;
BVv = params.epsilon*(params.beta*Vu - params.gamma*Vv);
if shift.use_reaction_shift
    BbarVu = shift.dbar*Vu - Vv;
    BbarVv = params.epsilon*(params.beta*Vu - params.gamma*Vv);
else
    BbarVu = zeros(size(Vu));
    BbarVv = zeros(size(Vv));
end
Jv = preconditioned_rhs - w0*[BVu(:) - BbarVu(:); ...
    BVv(:) - BbarVv(:)];

end

function Bbarv = fhn_reaction_shift_action(v, K2, params, shift)

if ~shift.use_reaction_shift
    Bbarv = zeros(size(v));
    return;
end

[Vu, Vv] = split_state(v, K2);
Bbarv = [shift.dbar*Vu(:) - Vv(:); ...
    params.epsilon*(params.beta*Vu(:) - params.gamma*Vv(:))];

end

function reaction = fhn_reaction_vector(y, K2, params)

[U, V] = split_state(y, K2);
[Ru, Rv] = fhn_reaction(U, V, params);
reaction = [Ru(:); Rv(:)];

end

function v = fhn_shifted_preconditioner( ...
    rhs, K2, precond_den_u, precond_den_v, shift)

if ~shift.use_reaction_shift
    v = fhn_diffusion_preconditioner( ...
        rhs, K2, precond_den_u, precond_den_v);
    return;
end

[Ru, Rv] = split_state(rhs, K2);
Ru_hat = fft2(Ru);
Rv_hat = fft2(Rv);
Vu_hat = (shift.p22.*Ru_hat - shift.p12*Rv_hat) ./ shift.det;
Vv_hat = (-shift.p21*Ru_hat + shift.p11.*Rv_hat) ./ shift.det;
Vu = real(ifft2(Vu_hat));
Vv = real(ifft2(Vv_hat));
v = [Vu(:); Vv(:)];

end

function v = fhn_diffusion_preconditioner( ...
    rhs, K2, precond_den_u, precond_den_v)

[Ru, Rv] = split_state(rhs, K2);
Vu = real(ifft2(fft2(Ru) ./ precond_den_u));
Vv = real(ifft2(fft2(Rv) ./ precond_den_v));
v = [Vu(:); Vv(:)];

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

function rhs = fhn_rhs(y, K2, params)

[U, V] = split_state(y, K2);
LapU = spectral_laplacian(U, K2);
LapV = spectral_laplacian(V, K2);
[Ru, Rv] = fhn_reaction(U, V, params);
rhs = [params.Du*LapU(:) + Ru(:); params.Dv*LapV(:) + Rv(:)];

end

function [Ru, Rv] = fhn_reaction(U, V, params)

Ru = U.*(U - params.a).*(1 - U) - V;
Rv = params.epsilon*(params.beta*U - params.gamma*V - params.sigma);

end

function [U, V] = split_state(y, K2)

m = numel(K2);
if numel(y) ~= 2*m
    error('FitzHugh--Nagumo state must have length 2*nx*ny.');
end
U = reshape(y(1:m), size(K2));
V = reshape(y(m+1:2*m), size(K2));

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

