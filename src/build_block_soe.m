function cmpinfo = build_block_soe(w, maxF, tau_h, comp_opts)
% BUILD_BLOCK_SOE Fit local SOEs using inherited coefficient-residual budgets.
% maxF is the RHS norm bound; tau_h is the absolute history-error budget.

w = w(:);
N = length(w) - 1;
opts = parse_block_options(comp_opts, N);

[blocks_cmp, blocks_exact] = build_local_tail_partition( ...
    w, maxF, tau_h, opts);

tail_l1 = sum([blocks_cmp.tail_l1]);
hist_bd = maxF * tail_l1;
tau_sum = sum([blocks_cmp.tau_local]);
R_total = round(sum([blocks_cmp.R]));
exact_terms = round(sum([blocks_exact.width]));

% This aggregate certificate follows from the local acceptance tests and
% conserved inherited budgets; it does not select or modify the partition.
if hist_bd > tau_h
    error(['Block-SOE certificate failed: F_bd*sum(rho_I) ', ...
        '= %.16e exceeds tau_hist = %.16e.'], hist_bd, tau_h);
end

planner = struct('search_policy', 'first_acceptable_rank_then_bisect', ...
    'tested_ranks', opts.Rmin:opts.Rmax, ...
    'tested_rank_count', opts.Rmax - opts.Rmin + 1);

cmpinfo = struct();
cmpinfo.method            = 'block_soe';
cmpinfo.M0                = opts.Ms;
cmpinfo.Ms                = opts.Ms;
cmpinfo.R                 = R_total;
cmpinfo.R_total           = R_total;
cmpinfo.cost              = opts.Ms + R_total + exact_terms;
cmpinfo.fit               = [];
cmpinfo.tail_range        = [opts.Ms + 1, N];
cmpinfo.blocks_cmp        = blocks_cmp;
cmpinfo.blocks_exact      = blocks_exact;
cmpinfo.block_count_cmp   = numel(blocks_cmp);
cmpinfo.block_count_exact = numel(blocks_exact);
cmpinfo.exact_tail_terms  = exact_terms;
cmpinfo.tol_hist_abs      = tau_h;
cmpinfo.tail_l1           = tail_l1;
cmpinfo.hist_bound        = hist_bd;
cmpinfo.hist_budget_sum   = tau_sum;
cmpinfo.F_norm_bound      = maxF;
cmpinfo.beta_minus        = opts.beta_minus;
cmpinfo.beta_plus         = opts.beta_plus;
cmpinfo.Bmin              = opts.Bmin;
cmpinfo.lambda_reg        = opts.lambda_reg;
cmpinfo.weight_type       = opts.weight_type;
cmpinfo.planner           = planner;

end

function opts = parse_block_options(comp_opts, N)

opts = struct();
opts.Ms         = round(read_option(comp_opts, {'Ms', 'block_Ms'}, min(64, N)));
opts.Rmin       = round(read_option(comp_opts, {'Rmin_block'}, 1));
opts.Rmax       = round(read_option(comp_opts, {'Rmax'}, 30));
opts.Bmin       = round(read_option(comp_opts, {'Bmin', 'block_min_width'}, 3));
opts.beta_minus = read_option(comp_opts, {'beta_minus', 'beta_min'}, 0.1);
opts.beta_plus  = read_option(comp_opts, {'beta_plus', 'beta_max'}, 1.0);
opts.lambda_reg = read_option(comp_opts, {'gamma_reg', 'lambda_reg'}, 1e-14);
opts.weight_type = lower(char(string(read_option(comp_opts, {'weight_type'}, 'hybrid'))));
opts.verbose    = logical(read_option(comp_opts, {'verbose'}, false));

opts.Ms   = min(max(opts.Ms, 0), N);
opts.Rmin = max(opts.Rmin, 1);
opts.Rmax = max(opts.Rmax, opts.Rmin);
opts.Bmin = max(opts.Bmin, 1);

validateattributes(opts.beta_minus, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'}, mfilename, ...
    'comp_opts.beta_minus');
validateattributes(opts.beta_plus, {'numeric'}, ...
    {'scalar', 'real', 'finite', '>', opts.beta_minus}, mfilename, ...
    'comp_opts.beta_plus');
validateattributes(opts.lambda_reg, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'}, mfilename, ...
    'comp_opts.lambda_reg');
if ~strcmp(opts.weight_type, 'hybrid')
    error('VO_short_long_block_SOE:WeightType', ...
        'The local block construction uses hybrid least-squares weights.');
end

end

function [blocks_cmp, blocks_exact] = build_local_tail_partition( ...
    w, maxF, tau_h, opts)

N = numel(w) - 1;
if opts.Ms >= N
    blocks_cmp = repmat(empty_cmp_block(), 0, 1);
    blocks_exact = repmat(empty_exact_block(), 0, 1);
    return;
end

root = make_block(opts.Ms + 1, N, w);
[blocks_cmp, blocks_exact] = partition_local_block( ...
    w, root, maxF, tau_h, opts);

end

function [blocks_cmp, blocks_exact] = partition_local_block( ...
    w, blk, maxF, tau_I, opts)

blocks_cmp = repmat(empty_cmp_block(), 0, 1);
blocks_exact = repmat(empty_exact_block(), 0, 1);
wt = w(blk.L + 1:blk.U + 1);

% The manuscript tests every integer rank, without a block-width or
% aggregate-rank restriction. Acceptance uses the unweighted L1 residual.
for R = opts.Rmin:opts.Rmax
    fit = fit_local_block_soe(wt, blk.L, blk.U, R, opts);
    rho_I = sum(abs(wt - fit.w_fit(:)));
    if maxF * rho_I <= tau_I
        blocks_cmp = make_compressed_block(blk, fit, wt, maxF, tau_I);
        if opts.verbose
            fprintf('  block [%5d,%5d], tau = %.3e -> accepted with R = %d\n', ...
                blk.L, blk.U, tau_I, R);
        end
        return;
    end
end

if blk.width <= opts.Bmin
    % The unused local budget is discarded with this exact terminal block.
    blocks_exact = blk;
    if opts.verbose
        fprintf('  block [%5d,%5d], tau = %.3e -> kept exact\n', ...
            blk.L, blk.U, tau_I);
    end
    return;
end

mid = floor((blk.L + blk.U) / 2);
left = make_block(blk.L, mid, w);
right = make_block(mid + 1, blk.U, w);
if blk.mass > 0
    tau_left = tau_I * (left.mass / blk.mass);
else
    tau_left = tau_I * (left.width / blk.width);
end
tau_right = tau_I - tau_left;

if opts.verbose
    fprintf('  block [%5d,%5d], tau = %.3e -> bisected\n', ...
        blk.L, blk.U, tau_I);
end
[left_cmp, left_exact] = partition_local_block( ...
    w, left, maxF, tau_left, opts);
[right_cmp, right_exact] = partition_local_block( ...
    w, right, maxF, tau_right, opts);
blocks_cmp = [left_cmp; right_cmp];
blocks_exact = [left_exact; right_exact];

end

function cmp_blk = make_compressed_block(blk, fit, wt, maxF, tau_local)

cmp_blk = empty_cmp_block();
cmp_blk.L           = blk.L;
cmp_blk.U           = blk.U;
cmp_blk.width       = blk.width;
cmp_blk.mass        = blk.mass;
cmp_blk.R           = numel(fit.a);
cmp_blk.a           = fit.a(:);
cmp_blk.b           = fit.b(:);
cmp_blk.z           = fit.z(:);
cmp_blk.zL          = fit.z(:) .^ blk.L;
cmp_blk.zU1         = fit.z(:) .^ (blk.U + 1);
cmp_blk.w_fit       = fit.w_fit(:);
cmp_blk.omega       = fit.omega(:);
cmp_blk.b_lower     = fit.b_lower;
cmp_blk.b_upper     = fit.b_upper;
cmp_blk.relerr2     = fit.relerr2;
cmp_blk.relerrinf   = fit.relerrinf;
cmp_blk.tail_l1     = sum(abs(wt(:) - fit.w_fit(:)));
cmp_blk.hist_defect = maxF * cmp_blk.tail_l1;
cmp_blk.tau_local   = tau_local;

end

function fit = fit_local_block_soe(wt, L, U, R, opts)

wt = wt(:);
ell = (L:U)';
blo = opts.beta_minus / U;
bhi = opts.beta_plus / L;
if R == 1
    b = sqrt(blo * bhi);
else
    b = logspace(log10(blo), log10(bhi), R)';
end

local_max = max(abs(wt));
if local_max == 0
    omega = 1e10 * ones(size(wt));
else
    omega = 1 ./ max(abs(wt), 1e-10 * local_max);
end
sqrtw = sqrt(omega);
A = exp(-ell * b.');
Aw = bsxfun(@times, A, sqrtw);
M = [Aw; sqrt(opts.lambda_reg) * eye(R)];
rhs = [sqrtw .* wt; zeros(R, 1)];
a = M \ rhs;

w_fit = A * a;

fit = struct();
fit.a         = a(:);
fit.b         = b(:);
fit.z         = exp(-b(:));
fit.w_fit     = w_fit(:);
fit.b_lower   = blo;
fit.b_upper   = bhi;
fit.relerr2   = norm(wt - w_fit, 2) / max(norm(wt, 2), 1e-16);
fit.relerrinf = norm(wt - w_fit, inf) / max(norm(wt, inf), 1e-16);
fit.omega     = omega;

end

function value = read_option(opts, names, default_value)

value = default_value;

for k = 1:numel(names)
    key = names{k};
    if isfield(opts, key) && ~isempty(opts.(key))
        value = opts.(key);
        return;
    end
end

end

function blk = make_block(L, U, w)

blk = struct();
blk.L     = L;
blk.U     = U;
blk.width = U - L + 1;
blk.mass  = sum(abs(w(L + 1:U + 1)));

end

function blk = empty_cmp_block()

blk = struct();
blk.L           = [];
blk.U           = [];
blk.width       = [];
blk.mass        = [];
blk.R           = [];
blk.a           = [];
blk.b           = [];
blk.z           = [];
blk.zL          = [];
blk.zU1         = [];
blk.w_fit       = [];
blk.omega       = [];
blk.b_lower     = [];
blk.b_upper     = [];
blk.relerr2     = [];
blk.relerrinf   = [];
blk.tail_l1     = [];
blk.hist_defect = [];
blk.tau_local   = [];

end

function blk = empty_exact_block()

blk = struct();
blk.L     = [];
blk.U     = [];
blk.width = [];
blk.mass  = [];

end

