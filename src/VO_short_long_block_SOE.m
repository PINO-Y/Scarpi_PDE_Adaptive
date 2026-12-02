function cmpinfo = VO_short_long_block_SOE(w, Fraw, PhiHist_raw, y0_raw, ...
    raw_err_inf, h, comp_opts, budget_opts)
%VO_SHORT_LONG_BLOCK_SOE Local-budget adaptive blockwise SOE compression.

w = w(:);

if isempty(Fraw)
    Fraw = [];
elseif isvector(Fraw)
    Fraw = reshape(Fraw, 1, []);
else
    Fraw = reshape(Fraw, size(Fraw, 1), []);
end

if isempty(PhiHist_raw)
    PhiHist_raw = [];
elseif isvector(PhiHist_raw)
    PhiHist_raw = reshape(PhiHist_raw, 1, []);
else
    PhiHist_raw = reshape(PhiHist_raw, size(PhiHist_raw, 1), []);
end

y0_raw = y0_raw(:);

tau_h = compute_total_history_budget(raw_err_inf, h, budget_opts);

if isfield(comp_opts, 'l2_scale') && ~isempty(comp_opts.l2_scale)
    l2_scale = comp_opts.l2_scale;
else
    l2_scale = 1;
end
validateattributes(l2_scale, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'positive'}, mfilename, ...
    'comp_opts.l2_scale');

if isfield(comp_opts, 'maxF_override') && ~isempty(comp_opts.maxF_override)
    maxF = comp_opts.maxF_override;
else
    maxF = l2_scale * max(vecnorm(Fraw, 2, 1));
end
if isempty(maxF)
    maxF = 0;
end
validateattributes(maxF, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative'}, mfilename, ...
    'F-norm bound');

cmpinfo = build_block_soe(w, maxF, tau_h, comp_opts);
blocks_cmp = cmpinfo.blocks_cmp;
blocks_exact = cmpinfo.blocks_exact;
if isfield(comp_opts, 'compute_tail_diagnostics') ...
        && ~comp_opts.compute_tail_diagnostics
    tail_exact_raw = [];
    tail_approx_raw = [];
else
    [tail_exact_raw, tail_approx_raw] = tail_history_raw_curves_block( ...
        w, Fraw, PhiHist_raw, y0_raw, blocks_cmp, blocks_exact, cmpinfo.Ms);
end

if isempty(tail_exact_raw)
    cmpinfo.hist_proxy = NaN;
else
    cmpinfo.hist_proxy = l2_scale * max(vecnorm( ...
        tail_exact_raw - tail_approx_raw, 2, 1));
end
cmpinfo.tail_exact_raw    = tail_exact_raw;
cmpinfo.tail_approx_raw   = tail_approx_raw;
cmpinfo.l2_scale = l2_scale;

if isfield(comp_opts, 'verbose') && comp_opts.verbose
    fprintf('\nLocal block SOE model:\n');
    fprintf('  Ms                     = %d\n', cmpinfo.Ms);
    fprintf('  beta_minus             = %.6e\n', cmpinfo.beta_minus);
    fprintf('  beta_plus              = %.6e\n', cmpinfo.beta_plus);
    fprintf('  compressed blocks      = %d\n', cmpinfo.block_count_cmp);
    fprintf('  exact tail blocks      = %d\n', cmpinfo.block_count_exact);
    fprintf('  total SOE rank         = %d\n', cmpinfo.R_total);
    fprintf('  exact tail terms       = %d\n', cmpinfo.exact_tail_terms);
    fprintf('  cost = Ms + R + exact  = %d\n', cmpinfo.cost);
    fprintf('  tol_hist_abs           = %.6e\n', cmpinfo.tol_hist_abs);
    fprintf('  tail L1 error          = %.6e\n', cmpinfo.tail_l1);
    fprintf('  hist bound (sum)       = %.6e\n', cmpinfo.hist_bound);
    fprintf('  allocated tau sum      = %.6e\n', cmpinfo.hist_budget_sum);
    fprintf('  hist proxy             = %.6e\n', cmpinfo.hist_proxy);
    print_block_summary(blocks_cmp, blocks_exact);
end

end

function tau_h = compute_total_history_budget(raw_err_inf, h, budget_opts)

switch lower(budget_opts.mode)
    case 'relative_to_raw'
        tau_h = budget_opts.factor * raw_err_inf;
    case 'hp'
        tau_h = budget_opts.Chp * h^(budget_opts.p);
    case 'hp_log'
        if ~isfield(budget_opts, 'N') || isempty(budget_opts.N)
            error('budget_opts.N is required for mode ''hp_log''.');
        end
        tau_h = budget_opts.Chp * h^(budget_opts.p) ...
            / (1 + log(budget_opts.N + 1));
    case 'absolute'
        tau_h = budget_opts.value;
    otherwise
        error(['Unknown budget mode. Use relative_to_raw, hp, ', ...
            'hp_log, or absolute.']);
end

validateattributes(tau_h, {'numeric'}, ...
    {'scalar', 'real', 'finite', 'nonnegative'}, mfilename, ...
    'total history-error budget');

end

function [tail_exact, tail_approx] = tail_history_raw_curves_block( ...
    w, Fraw, PhiHist_raw, y0_raw, blocks_cmp, blocks_exact, Ms)

w = w(:);
N = length(w) - 1;
Nx = size(Fraw, 1);

tail_exact  = zeros(Nx, N);
tail_approx = zeros(Nx, N);

states = cell(numel(blocks_cmp), 1);
for j = 1:numel(blocks_cmp)
    states{j} = zeros(Nx, blocks_cmp(j).R);
end

for n = 1:N
    Ls = min(n, Ms);
    if Ls > 0
        shortPart = Fraw(:, n:-1:n-Ls+1) * w(2:Ls+1);
    else
        shortPart = zeros(Nx, 1);
    end

    tail_exact(:,n) = PhiHist_raw(:,n) - y0_raw - shortPart;

    cmpPart = zeros(Nx, 1);
    for j = 1:numel(blocks_cmp)
        blk = blocks_cmp(j);
        Fin  = get_history_column(Fraw, n - blk.L);
        Fout = get_history_column(Fraw, n - blk.U - 1);
        states{j} = bsxfun(@times, states{j}, blk.z.') ...
            + Fin * blk.zL.' - Fout * blk.zU1.';
        cmpPart = cmpPart + states{j} * blk.a;
    end

    exactPart = exact_block_sum(Fraw, w, n, blocks_exact);
    tail_approx(:,n) = cmpPart + exactPart;
end

if Nx == 1
    tail_exact  = tail_exact(:);
    tail_approx = tail_approx(:);
end

end

function exactPart = exact_block_sum(Fraw, w, n, blocks_exact)

Nx = size(Fraw, 1);
exactPart = zeros(Nx, 1);

for j = 1:numel(blocks_exact)
    blk = blocks_exact(j);
    if n < blk.L
        continue;
    end

    Ueff = min(blk.U, n);
    exactPart = exactPart ...
        + Fraw(:, n-blk.L+1:-1:n-Ueff+1) * w(blk.L+1:Ueff+1);
end

end

function col = get_history_column(Fraw, idx)

Nx = size(Fraw, 1);

if idx < 0 || idx > size(Fraw, 2) - 1
    col = zeros(Nx, 1);
else
    col = Fraw(:, idx + 1);
end

end

function print_block_summary(blocks_cmp, blocks_exact)

if isempty(blocks_cmp) && isempty(blocks_exact)
    fprintf('  block summary          : no tail blocks\n');
    return;
end

fprintf('\n  Compressed block details:\n');
if isempty(blocks_cmp)
    fprintf('    (none)\n');
else
    for j = 1:numel(blocks_cmp)
        blk = blocks_cmp(j);
        fprintf(['    #%02d  [%5d,%5d], width = %5d, R = %3d, ', ...
            'b in [%.3e, %.3e], tailL1 = %.3e, defect = %.3e, tau = %.3e\n'], ...
            j, blk.L, blk.U, blk.width, blk.R, blk.b_lower, blk.b_upper, ...
            blk.tail_l1, blk.hist_defect, blk.tau_local);
    end
end

fprintf('  Exact block details:\n');
if isempty(blocks_exact)
    fprintf('    (none)\n');
else
    for j = 1:numel(blocks_exact)
        blk = blocks_exact(j);
        fprintf('    #%02d  [%5d,%5d], width = %5d, kept exact\n', ...
            j, blk.L, blk.U, blk.width);
    end
end

end

