function diagnostics = compute_soe_defect_diagnostics( ...
    w, FU, cmpinfo, weight_info, step_residual, tau_weight, throw_on_failure)
%COMPUTE_SOE_DEFECT_DIAGNOSTICS A posteriori BE-SOE defect diagnostics.
%
% The history diagnostic is evaluated from the saved numerical trajectory
% by FFT convolution with the realized blockwise weight error.  The weight
% diagnostic is the trajectory scale times the l1 difference between the
% last two Cauchy-FFT recovery levels.

if nargin < 7 || isempty(throw_on_failure)
    throw_on_failure = true;
end
validateattributes(throw_on_failure, {'logical','numeric'}, ...
    {'scalar'}, mfilename, 'throw_on_failure');
throw_on_failure = logical(throw_on_failure);

w = w(:);
N = numel(w) - 1;
if size(FU, 2) < N + 1
    error('FU must contain F^0,...,F^N.');
end

l2_scale = cmpinfo.l2_scale;
F_used = FU(:, 1:N);
F_star_num = l2_scale * max(vecnorm(FU(:, 1:N+1), 2, 1));
F_bd = cmpinfo.F_norm_bound;
if F_bd > 0
    chi_F = F_star_num / F_bd;
elseif F_star_num == 0
    chi_F = 0;
else
    chi_F = Inf;
end

w_cmp = w;
for j = 1:numel(cmpinfo.blocks_cmp)
    block = cmpinfo.blocks_cmp(j);
    w_cmp(block.L + 1:block.U + 1) = block.w_fit(:);
end
delta_w_hist = w_cmp(2:N + 1) - w(2:N + 1);
epsilon_hist = trajectory_convolution_max_norm( ...
    F_used, delta_w_hist, l2_scale);

recovery_l1 = weight_info.fft_check_l1_abserr;
epsilon_weight = F_star_num * recovery_l1;
epsilon_alg = max(step_residual(:));

diagnostics = struct();
diagnostics.F_star_num = F_star_num;
diagnostics.F_bd = F_bd;
diagnostics.chi_F = chi_F;
diagnostics.tau_hist = cmpinfo.tol_hist_abs;
diagnostics.tau_hist_effective = chi_F * cmpinfo.tol_hist_abs;
diagnostics.epsilon_hist = epsilon_hist;
diagnostics.design_bound = cmpinfo.hist_bound;
diagnostics.posteriori_bound = F_star_num * cmpinfo.tail_l1;
posteriori_slack = 100*eps(max(1, abs(diagnostics.posteriori_bound)));
diagnostics.design_certified = ...
    diagnostics.design_bound <= diagnostics.tau_hist;
diagnostics.F_bound_certified = F_star_num <= F_bd;
diagnostics.posteriori_bound_certified = ...
    diagnostics.posteriori_bound <= diagnostics.tau_hist;
diagnostics.realized_budget_certified = ...
    epsilon_hist <= diagnostics.tau_hist;
% Only the independently evaluated FFT convolution needs roundoff slack;
% the design and trajectory acceptance inequalities above are not relaxed.
diagnostics.history_certified = ...
    epsilon_hist <= diagnostics.posteriori_bound + posteriori_slack;
diagnostics.dual_certified = diagnostics.design_certified ...
    && diagnostics.F_bound_certified ...
    && diagnostics.posteriori_bound_certified ...
    && diagnostics.realized_budget_certified ...
    && diagnostics.history_certified;
diagnostics.weight_recovery_l1 = recovery_l1;
diagnostics.epsilon_weight = epsilon_weight;
diagnostics.tau_weight = tau_weight;
diagnostics.weight_diagnostic_within_history_budget = epsilon_weight <= tau_weight;
diagnostics.weight_certified = weight_info.doubling_passed;
diagnostics.epsilon_alg = epsilon_alg;
diagnostics.L_check_coarse = weight_info.L_check_coarse;
diagnostics.L_check_fine = weight_info.L_check_fine;

if throw_on_failure && ~diagnostics.history_certified
    error(['Realized history defect %.6e exceeds the a posteriori ', ...
        'envelope F_num^* sum_I rho_I = %.6e.'], ...
        epsilon_hist, diagnostics.posteriori_bound);
end
if throw_on_failure && ~diagnostics.dual_certified
    error(['F_bd dual certificate failed: design=%d, envelope=%d, ', ...
        'posterior=%d, realized=%d, convolution=%d.'], ...
        diagnostics.design_certified, diagnostics.F_bound_certified, ...
        diagnostics.posteriori_bound_certified, ...
        diagnostics.realized_budget_certified, ...
        diagnostics.history_certified);
end
if throw_on_failure && ~diagnostics.weight_certified
    error('The prescribed successive-doubling weight-recovery test failed.');
end

end

function max_norm = trajectory_convolution_max_norm(F, delta_w, l2_scale)

N = size(F, 2);
if N == 0 || ~any(delta_w)
    max_norm = 0;
    return;
end

nfft = 2^nextpow2(2*N - 1);
weight_fft = fft(delta_w(:).', nfft, 2);
norm_squared = zeros(1, N);
chunk_size = 128;

for first_row = 1:chunk_size:size(F, 1)
    last_row = min(size(F, 1), first_row + chunk_size - 1);
    values = ifft( ...
        fft(F(first_row:last_row, :), nfft, 2) .* weight_fft, ...
        [], 2, 'symmetric');
    norm_squared = norm_squared + sum(values(:, 1:N).^2, 1);
end

max_norm = l2_scale * sqrt(max(norm_squared));

end
