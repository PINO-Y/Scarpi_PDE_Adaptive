function cmpinfo = build_single_soe(w, maxF, tol_hist_abs, comp_opts, tie_break)
%BUILD_SINGLE_SOE Fit a full-tail SOE under a coefficient L1 residual budget.
% Decay rates act on discrete lags; no time-step scaling is applied here.
% The optional tie_break(fit,M0) preserves legacy equal-cost selection.

if nargin < 5
    tie_break = [];
end
w = w(:);
N = length(w) - 1;

if isfield(comp_opts, 'M0_candidates') && ~isempty(comp_opts.M0_candidates)
    M0_candidates = unique(comp_opts.M0_candidates(:).');
    M0_candidates = M0_candidates(M0_candidates >= 0 & M0_candidates <= N);
else
    M0_candidates = generate_M0_candidates(N);
end

best.cost         = inf;
best.M0           = N;
best.R            = 0;
best.fit          = empty_tail_fit();
best.tail_l1      = 0;
best.hist_bound   = 0;
best.hist_proxy   = 0;
best.tol_hist_abs = tol_hist_abs;
% Preserve the evidence for a failed prescribed-rank comparison as well as
% for a successful fit. These diagnostics do not influence rank selection.
trials = struct('M0', {}, 'R', {}, 'tail_l1', {}, 'hist_bound', {}, ...
    'accepted', {});

for M0 = M0_candidates
    if isfinite(best.cost)
        if M0 >= N
            if M0 > best.cost
                break;
            end
        else
            Nt_here = N - M0;
            if Nt_here < comp_opts.Rmin
                min_cost_here = inf;
            else
                min_cost_here = M0 + comp_opts.Rmin;
            end
            if min_cost_here > best.cost
                break;
            end
        end
    end

    if M0 >= N
        cand.cost         = M0;
        cand.M0           = M0;
        cand.R            = 0;
        cand.fit          = empty_tail_fit();
        cand.tail_l1      = 0;
        cand.hist_bound   = 0;
        cand.hist_proxy   = 0;
        cand.tol_hist_abs = tol_hist_abs;
        best = update_best_candidate(best, cand);
        continue;
    end

    wt = w(M0+2:end);
    Nt = numel(wt);
    Rmax_here = min(comp_opts.Rmax, Nt);

    found_for_this_M0 = false;

    for R = comp_opts.Rmin:Rmax_here
        if isfinite(best.cost) && (M0 + R > best.cost)
            break;
        end

        fit = fit_tail_soe_fixed_nodes(wt, R, comp_opts);
        tail_l1    = sum(abs(wt - fit.w_fit(:)));
        hist_bound = maxF * tail_l1;
        trials(end+1) = struct('M0', M0, 'R', R, ...
            'tail_l1', tail_l1, 'hist_bound', hist_bound, ...
            'accepted', hist_bound <= tol_hist_abs); %#ok<AGROW>

        if hist_bound <= tol_hist_abs
            cand.cost         = M0 + R;
            cand.M0           = M0;
            cand.R            = R;
            cand.fit          = fit;
            cand.tail_l1      = tail_l1;
            cand.hist_bound   = hist_bound;
            cand.tol_hist_abs = tol_hist_abs;

            if (cand.cost < best.cost) || ...
                    (cand.cost == best.cost && cand.hist_bound <= best.hist_bound)
                if ~isempty(tie_break)
                    cand.hist_proxy = tie_break(fit, M0);
                else
                    cand.hist_proxy = 0;
                end
            else
                cand.hist_proxy = inf;
            end

            best = update_best_candidate(best, cand);
            found_for_this_M0 = true;
            break;
        end
    end

    if comp_opts.verbose
        if found_for_this_M0
            fprintf('  M0 = %4d: first feasible R found.\n', M0);
        else
            fprintf('  M0 = %4d: no feasible R <= Rmax.\n', M0);
        end
    end
end
cmpinfo = best;
cmpinfo.trials         = trials;
cmpinfo.method          = 'single_tail';
cmpinfo.variant         = 'global_cutoff';
cmpinfo.Ms              = cmpinfo.M0;
cmpinfo.R_total         = cmpinfo.R;
cmpinfo.blocks_cmp      = struct('L', {}, 'U', {}, 'R', {}, 'a', {}, ...
    'z', {}, 'zL', {}, 'zU1', {});
cmpinfo.blocks_exact    = struct('L', {}, 'U', {}, 'width', {}, 'mass', {});
cmpinfo.exact_tail_terms = 0;
cmpinfo.block_count_cmp = double(cmpinfo.R > 0);
cmpinfo.block_count_exact = 0;
cmpinfo.tail_range      = [cmpinfo.M0 + 1, N];
cmpinfo.fit_mode        = 'shifted_tail';
cmpinfo.F_norm_bound    = maxF;

end

function fit = fit_tail_soe_fixed_nodes(wt, R, opts)

wt = wt(:);
Nt = length(wt);
m  = (1:Nt)';

b = logspace(log10(opts.bmin), log10(opts.bmax), R)';
A = exp(-m * b.');

switch lower(opts.weight_type)
    case 'absolute'
        omega = ones(size(wt));
    case 'relative'
        omega = 1 ./ max(abs(wt), 1e-14);
    case 'hybrid'
        omega = 1 ./ max(abs(wt), 1e-10 * max(abs(wt)));
    otherwise
        error('Unknown weight_type. Use absolute / relative / hybrid.');
end
sqrtw = sqrt(omega(:));

Aw = bsxfun(@times, A, sqrtw);
yw = sqrtw .* wt;

if opts.lambda_reg > 0
    M   = [Aw; sqrt(opts.lambda_reg) * eye(R)];
    rhs = [yw; zeros(R,1)];
    a = M \ rhs;
else
    a = Aw \ yw;
end

w_fit = A * a;

relerr2   = norm(wt - w_fit, 2) / max(norm(wt,2), 1e-16);
relerrinf = norm(wt - w_fit, inf) / max(norm(wt,inf), 1e-16);

fit = struct();
fit.a         = a(:);
fit.b         = b(:);
fit.z         = exp(-b(:));
fit.w_fit     = w_fit(:);
fit.m         = m(:);
fit.relerr2   = relerr2;
fit.relerrinf = relerrinf;
fit.omega     = omega(:);

end

function fit = empty_tail_fit()

fit = struct();
fit.a         = [];
fit.b         = [];
fit.z         = [];
fit.w_fit     = [];
fit.m         = [];
fit.relerr2   = 0;
fit.relerrinf = 0;
fit.omega     = [];

end

function best = update_best_candidate(best, cand)

% Break equal-cost ties by the certified bound, then the optional tie score.
take = cand.cost < best.cost ...
    || (cand.cost == best.cost && cand.hist_bound < best.hist_bound) ...
    || (cand.cost == best.cost && cand.hist_bound == best.hist_bound ...
        && cand.hist_proxy < best.hist_proxy);

if take
    best = cand;
end

end

function M0_candidates = generate_M0_candidates(N)

base_small = [0 1 2 4 8 12 16 24 32 48 64 96 128 160 192 256 320 384 512 640 768 896 1024];
base_small = base_small(base_small <= N);

frac_grid = round(N * [0.01 0.02 0.05 0.10 0.15 0.20 0.30 0.40 0.50 0.60 0.70 0.80 0.90 0.95 0.98 0.99]);
frac_grid = frac_grid(frac_grid >= 0 & frac_grid <= N);

ntail_grid = unique(round(logspace(0, log10(max(N, 1)), 24)));
ntail_grid = ntail_grid(ntail_grid >= 0 & ntail_grid <= N);
near_full_grid = N - ntail_grid;
near_full_grid = near_full_grid(near_full_grid >= 0 & near_full_grid <= N);

M0_candidates = unique([base_small, frac_grid, near_full_grid, N]);

end

