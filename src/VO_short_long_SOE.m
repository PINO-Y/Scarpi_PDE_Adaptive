function cmpinfo = VO_short_long_SOE(w, Fraw, PhiHist_raw, y0_raw, ...
    raw_err_inf, h, comp_opts, budget_opts)
%VO_SHORT_LONG_SOE Fit the single-tail SOE comparison at a fixed error budget.

w = w(:);

if isempty(Fraw)
    Fraw = [];
elseif isvector(Fraw)
    Fraw = reshape(Fraw, 1, []);
else
    Fraw = reshape(Fraw, size(Fraw,1), []);
end

if isempty(PhiHist_raw)
    PhiHist_raw = [];
elseif isvector(PhiHist_raw)
    PhiHist_raw = reshape(PhiHist_raw, 1, []);
else
    PhiHist_raw = reshape(PhiHist_raw, size(PhiHist_raw,1), []);
end

y0_raw = y0_raw(:);
compute_tail_diagnostics = true;
if isfield(comp_opts, 'compute_tail_diagnostics') && ~isempty(comp_opts.compute_tail_diagnostics)
    compute_tail_diagnostics = logical(comp_opts.compute_tail_diagnostics);
end

switch lower(budget_opts.mode)
    case 'relative_to_raw'
        tol_hist_abs = budget_opts.factor * raw_err_inf;
    case 'hp'
        tol_hist_abs = budget_opts.Chp * h^(budget_opts.p);
    case 'hp_log'
        if ~isfield(budget_opts, 'N') || isempty(budget_opts.N)
            error('budget_opts.N is required for mode ''hp_log''.');
        end
        tol_hist_abs = budget_opts.Chp * h^(budget_opts.p) ...
            / (1 + log(budget_opts.N + 1));
    case 'absolute'
        tol_hist_abs = budget_opts.value;
    otherwise
        error(['Unknown budget mode. Use relative_to_raw, hp, ', ...
            'hp_log, or absolute.']);
end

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

tie_break = [];
if compute_tail_diagnostics
    tie_break = @(fit, M0) tail_history_proxy_on_raw_history( ...
        w, Fraw, PhiHist_raw, y0_raw, fit, M0);
end
cmpinfo = build_single_soe(w, maxF, tol_hist_abs, comp_opts, tie_break);


if compute_tail_diagnostics
    [tail_exact_raw, tail_approx_raw] = tail_history_raw_curves( ...
        w, Fraw, PhiHist_raw, y0_raw, cmpinfo.fit, cmpinfo.M0);
    hist_proxy = cmpinfo.hist_proxy;
else
    tail_exact_raw = [];
    tail_approx_raw = [];
    hist_proxy = NaN;
end

cmpinfo.l2_scale = l2_scale;
cmpinfo.hist_proxy = hist_proxy;
cmpinfo.tail_exact_raw = tail_exact_raw;
cmpinfo.tail_approx_raw = tail_approx_raw;

if comp_opts.verbose
    fprintf('\nSelected compression model:\n');
    fprintf('  M0                = %d\n', cmpinfo.M0);
    fprintf('  R                 = %d\n', cmpinfo.R);
    fprintf('  cost = M0 + R     = %d\n', cmpinfo.cost);
    fprintf('  tol_hist_abs      = %.6e\n', cmpinfo.tol_hist_abs);
    fprintf('  tail L1 error     = %.6e\n', cmpinfo.tail_l1);
    fprintf('  hist bound        = %.6e\n', cmpinfo.hist_bound);
    fprintf('  hist proxy        = %.6e\n', cmpinfo.hist_proxy);
end

end

function hist_proxy = tail_history_proxy_on_raw_history(w, Fraw, PhiHist_raw, y0_raw, fit, M0)

[tail_exact_raw, tail_approx_raw] = tail_history_raw_curves( ...
    w, Fraw, PhiHist_raw, y0_raw, fit, M0);
hist_proxy = max(abs(tail_exact_raw(:) - tail_approx_raw(:)));

end

function [tail_exact, tail_approx] = tail_history_raw_curves( ...
    w, Fraw, PhiHist_raw, y0_raw, fit, M0)

w = w(:);

if isvector(Fraw)
    Fraw = reshape(Fraw, 1, []);
else
    Fraw = reshape(Fraw, size(Fraw,1), []);
end

if isvector(PhiHist_raw)
    PhiHist_raw = reshape(PhiHist_raw, 1, []);
else
    PhiHist_raw = reshape(PhiHist_raw, size(PhiHist_raw,1), []);
end

y0_raw = y0_raw(:);

N  = length(w) - 1;
Nx = size(Fraw, 1);

tail_exact  = zeros(Nx, N);
tail_approx = zeros(Nx, N);

if isempty(fit.a)
    if Nx == 1
        tail_exact  = tail_exact(:);
        tail_approx = tail_approx(:);
    end
    return;
end

a = fit.a(:);
z = fit.z(:).';
R = numel(a);

q = zeros(Nx, R);

for n = 1:N
    L = min(n, M0);
    if L > 0
        shortPart = Fraw(:, n:-1:n-L+1) * w(2:L+1);
    else
        shortPart = zeros(Nx, 1);
    end

    tail_exact(:,n) = PhiHist_raw(:,n) - y0_raw - shortPart;

    if n > M0
        Gdelay = Fraw(:, n - M0);
        q = bsxfun(@times, q, z) + Gdelay * z;
        tail_approx(:,n) = q * a;
    end
end

if Nx == 1
    tail_exact  = tail_exact(:);
    tail_approx = tail_approx(:);
end

end

