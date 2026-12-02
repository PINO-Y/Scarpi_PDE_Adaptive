%EXPERIMENT_ODE Stiff manufactured ODE and SOE comparisons.
%% Parameters
sim_para = struct('model','ode');
sim_para.alpha = [0.4,0.9,1e-2];
sim_para.t0 = 0;
sim_para.tfinal = 200;
sim_para.h_list = 2.^(-(3:8));
sim_para.verbose = true;
sim_para.timing_repeats = 3;
sim_para.j0_values = [32,64,128];
sim_para.j0_study_N = [12800,25600];
sim_para.exact_type = 'exponential'; % 'exponential' or 'mixed'
sim_para.talbot_nodes = 64;
sim_para.n_odes = 20;
sim_para.u0_coeff = [0.2,0.15];
sim_para.Cons_coeff = [0.2,0.10];
sim_para.Aamp_coeff = [0.4,0.20];
sim_para.lambda_exponents = [0,2];
sim_para.omega = 5e-2;
sim_para.comp_opts = struct('Rmax',30,'Rmin_block',1,'Ms',32,'Bmin',3, ...
    'beta_minus',0.1,'beta_plus',1,'weight_type','hybrid','lambda_reg',1e-14, ...
    'compute_tail_diagnostics',false,'l2_scale',1,'verbose',false);
sim_para.single_opts = struct('Rmin',1,'Rmax',300,'bmin',1e-4,'bmax',2, ...
    'weight_type','hybrid','lambda_reg',1e-14,'M0_candidates',32, ...
    'compute_tail_diagnostics',false,'l2_scale',1,'verbose',false);
sim_para.budget_opts = struct('mode','hp_log','p',1,'Chp',0.05);
sim_para.newton_opts = struct('rtol',1e-10,'atol',1e-12,'max_newton',30, ...
    'eta_max',0.1,'eta_min',1e-6,'eta_gamma',0.9, ...
    'linear_tol_factor',0.1,'gmres_restart',30,'gmres_max_iterations',300, ...
    'armijo_c1',1e-4,'backtrack_factor',0.5,'max_backtrack',40);
sim_para.restart_opts = struct('growth_factor',2,'max_restarts',3,'verbose',true);
output_name = 'ode';

%% Output
project_root = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(project_root,'src'));
output_dir = fullfile(project_root,'output',output_name);
assert(~isfolder(output_dir),'Use a new output_name for a fresh run.');
mkdir(output_dir);
diary(fullfile(output_dir,'run.log'));
source_files = experiment_source_manifest(project_root);
metadata = struct('configuration',sim_para,'source_files',source_files, ...
    'started_at',char(datetime('now')),'matlab_version',version,'computer',computer);
writelines(jsonencode(metadata,'PrettyPrint',true),fullfile(output_dir,'configuration.json'));

%% Solve
[model,alpha] = benchmark_model(sim_para);
sim = run_newton_benchmark(model,alpha,sim_para);
bench = compute_benchmark_results(sim);
bench.config = sim_para;
print_benchmark_summary(bench);

%% Save results
[block_summary,comparison_summary,j0_summary] = summary_tables(bench);
scaling = sim.scaling;
study = rmfield(sim.j0_study,{'block_runs','single_runs','block_info','single_info'});
metadata.finished_at = char(datetime('now'));
metadata.timing_definition = ['Separate three-run medians of recovery, fitting, ', ...
    'stepping and history replay; forcing and certificates excluded.'];
save(fullfile(output_dir,'manufactured_scaling_compact.mat'), ...
    'scaling','study','block_summary','comparison_summary','j0_summary','metadata','-v7');
writetable(block_summary,fullfile(output_dir,'manufactured_block_vs_fh.csv'));
writetable(comparison_summary,fullfile(output_dir,'manufactured_block_vs_single.csv'));
writetable(j0_summary,fullfile(output_dir,'manufactured_j0_sensitivity.csv'));
history_comparison = table(scaling.N,scaling.block_work_terms, ...
    scaling.N./scaling.block_work_terms,100*(1-scaling.block_work_terms./scaling.N), ...
    scaling.N+1,scaling.N+1,'VariableNames',{'FH_history_terms','Block_effective_terms', ...
    'effective_term_compression_ratio','effective_term_reduction_percent', ...
    'FH_retained_rhs_vectors','Block_retained_rhs_vectors'});
writetable(history_comparison,fullfile(output_dir,'manufactured_history_comparison.csv'));
write_table1_rows(fullfile(output_dir,'manufactured_table1_rows.tex'),block_summary);
writelines(jsonencode(run_diagnostics(sim),'PrettyPrint',true),fullfile(output_dir,'run_diagnostics.json'));
writelines(jsonencode(metadata,'PrettyPrint',true),fullfile(output_dir,'run_provenance.json'));

%% Figures
figures = gobjects(6,1);
figure_index = 0;
scaling = sim.scaling;
N = scaling.N;

% Part I: Block-BE-SOE versus BE-FH.
figure_index = figure_index+1;
fig = figure('Color','w','Position',[100,100,620,470]);
figures(figure_index)=fig;
loglog(sim.h_list, bench.raw_err_l2, 'ko-', ...
    sim.h_list, bench.cmp_err_l2, 'bs--', ...
    sim.h_list, bench.raw_err_l2(1)*sim.h_list/sim.h_list(1), 'k:', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
xlabel('$h$', 'Interpreter', 'latex');
ylabel('$E_2$', 'Interpreter', 'latex');
legend('BE--FH', 'Block--BE--SOE', '$O(h)$', ...
    'Location', 'northwest', 'Interpreter', 'latex');
title('Temporal error', 'Interpreter', 'latex');
grid on;

figure_index = figure_index+1;
fig = figure('Color','w','Position',[100,100,620,470]);
figures(figure_index)=fig;
history_curves = loglog(N, N, 'r^-', ...
    N, scaling.block_rank_sum, 'bo-', ...
    N, scaling.block_work_terms, 'ks-', ...
    N, scaling.block_count_cmp, 'd--', ...
    'LineWidth', 1.7, 'MarkerSize', 7);
history_curves(4).Color = [0.929, 0.694, 0.125];
xlabel('$N$', 'Interpreter', 'latex');
ylabel('number of terms or blocks', 'Interpreter', 'latex');
legend('BE--FH: $N$', 'Block: $\sum_I R_I$', ...
    'Block: $K_{\rm work}$', '$|\mathcal P_{\rm cmp}|$', ...
    'Location', 'northwest', 'Interpreter', 'latex', 'FontSize', 12);
title('Block representation', 'Interpreter', 'latex');
xlim([800, 1e5]);
ylim([1, 1e5]);
grid on;
set(gca, 'YMinorGrid', 'off');

figure_index = figure_index+1;
fig = figure('Color','w','Position',[100,100,620,470]);
figures(figure_index)=fig;
semilogx(N, scaling.speedup_history_block, 'bo-', ...
    N, scaling.speedup_total_block, 'ks--', ...
    N, scaling.work_speedup_block, 'd:', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
yline(1, 'k:', 'LineWidth', 1);
xlabel('$N$', 'Interpreter', 'latex');
ylabel('speedup over BE--FH', 'Interpreter', 'latex');
legend('history computation', 'total computation', ...
    'history-operation count', 'Location', 'northwest', ...
    'Interpreter', 'latex');
title('Block--BE--SOE speedup', 'Interpreter', 'latex');

grid on;

% Part II: Block-BE-SOE versus Single-BE-SOE at the main cutoff.
single_fit_failed = ~logical(scaling.single_feasible);
figure_index = figure_index+1;
fig = figure('Color','w','Position',[100,100,620,470]);
figures(figure_index)=fig;
loglog(N, scaling.D_inf_block, 'bo-', ...
    N, scaling.D_inf_single, 'rs--', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
last_single = find(~single_fit_failed & isfinite(scaling.D_inf_single), 1, 'last');
if any(single_fit_failed) && ~isempty(last_single)
    % The cross height is for display only, not a computed discrepancy.
    line(N(single_fit_failed), scaling.D_inf_single(last_single) + ...
        zeros(size(N(single_fit_failed))), 'Color', 'r', 'Marker', 'x', ...
        'LineStyle', 'none', 'LineWidth', 1.8, 'MarkerSize', 7, ...
        'HandleVisibility', 'off');
end
xlabel('$N$', 'Interpreter', 'latex');
ylabel('$D_\infty$', 'Interpreter', 'latex');
legend('Block--BE--SOE', 'Single--BE--SOE', ...
    'Location', 'southwest', ...
    'Interpreter', 'latex');
title('Trajectory discrepancy', 'Interpreter', 'latex');

grid on;

figure_index = figure_index+1;
fig = figure('Color','w','Position',[100,100,620,470]);
figures(figure_index)=fig;
single_effective_lower_bound = sim.comp_opts.Ms + sim_para.single_opts.Rmax;
semilogx(N, scaling.block_work_terms, 'bo-', ...
    N, scaling.single_effective_terms, 'rs--', ...
    N(single_fit_failed), single_effective_lower_bound + ...
        zeros(sum(single_fit_failed), 1), 'rx', ...
    'LineWidth', 1.8, 'MarkerSize', 7);
xlabel('$N$', 'Interpreter', 'latex');
ylabel('history terms', 'Interpreter', 'latex');
legend('$K_{\rm work}$', '$J_0+R$', 'Single not accepted', ...
    'Location', 'northwest', ...
    'Interpreter', 'latex');
title('History representation', 'Interpreter', 'latex');

grid on;

% Sensitivity to J0.
study = sim.j0_study;
figure_index = figure_index+1;
fig = figure('Color','w','Position',[100,100,620,470]);
figures(figure_index)=fig;
rank_budget=sim_para.single_opts.Rmax;
J0 = study.J0;
N = study.N;
colors = lines(numel(N));
hold on;
plot_handles = gobjects(3*numel(N), 1);
legend_entries = cell(3*numel(N), 1);
entry = 0;
for k = 1:numel(N)
    entry = entry + 1;
    plot_handles(entry) = plot(J0, study.block_work_terms(k,:), ...
        'o-', 'Color', colors(k,:), ...
        'LineWidth', 1.8, 'MarkerSize', 7, ...
        'MarkerFaceColor', colors(k,:));
    legend_entries{entry} = sprintf('Block, $N=%d$', N(k));
    feasible = logical(study.single_feasible(k,:));
    if any(feasible)
        entry = entry + 1;
        plot_handles(entry) = plot(J0(feasible), ...
            study.single_effective_terms(k,feasible), 's--', ...
            'Color', colors(k,:), 'LineWidth', 1.8, ...
            'MarkerSize', 7, 'MarkerFaceColor', 'w');
        legend_entries{entry} = sprintf('Single, $N=%d$', N(k));
    end
    failed = ~feasible;
    if any(failed)
        entry = entry + 1;
        plot_handles(entry) = plot(J0(failed), ...
            J0(failed) + rank_budget, 'x:', 'Color', colors(k,:), ...
            'LineWidth', 1.8, 'MarkerSize', 8);
        legend_entries{entry} = ...
            sprintf('Single not accepted, $N=%d$', N(k));
    end
end
xlabel('$J_0$', 'Interpreter', 'latex');
xticks(J0);
legend(plot_handles(1:entry), legend_entries(1:entry), ...
    'Location', 'best', ...
    'Interpreter', 'latex');
grid on;

ylabel('effective history terms', 'Interpreter', 'latex');
title('$J_0$ dependence of history size', 'Interpreter', 'latex');

grid on;

for k=1:numel(figures)
    axes_handles=findall(figures(k),'Type','axes');
    set(axes_handles,'FontSize',15,'TickLabelInterpreter','latex','LineWidth',0.8);
end
lg=findall(figures(6),'Type','legend'); lg.Location='northwest'; lg.FontSize=12;
limited_figures=[3,4,5,6];
x_ranges={[800,1e5],[800,1e5],[800,1e5],[20,140]};
y_ranges={[0,150],[1e-9,1.1e-6],[0,400],[60,550]};
for range_index=1:numel(limited_figures)
    ax=findall(figures(limited_figures(range_index)),'Type','axes');
    previous_x=x_ranges{range_index}; previous_y=y_ranges{range_index};
    % Extend the paper axis limits when new values lie outside them.
    drawnow;
    current_x = xlim(ax);
    current_y = ylim(ax);
    lines_in_axes = findall(ax, 'Type', 'line');
    x_values = [];
    y_values = [];
    for k = 1:numel(lines_in_axes)
        x_values = [x_values; lines_in_axes(k).XData(:)]; %#ok<AGROW>
        y_values = [y_values; lines_in_axes(k).YData(:)]; %#ok<AGROW>
    end
    x_values = x_values(isfinite(x_values));
    y_values = y_values(isfinite(y_values));
    if ~isempty(x_values)
        if min(x_values) < previous_x(1)
            previous_x(1) = min(current_x(1), min(x_values));
        end
        if max(x_values) > previous_x(2)
            previous_x(2) = max(current_x(2), max(x_values));
        end
    end
    if ~isempty(y_values)
        if min(y_values) < previous_y(1)
            previous_y(1) = min(current_y(1), min(y_values));
        end
        if max(y_values) > previous_y(2)
            previous_y(2) = max(current_y(2), max(y_values));
        end
    end
    xlim(ax, previous_x);
    ylim(ax, previous_y);
end
% Figure sizes used in the paper.
names = {'manufactured_block_convergence', 'manufactured_block_structure', ...
    'manufactured_block_speedup', 'manufactured_comparison_accuracy', ...
    'manufactured_comparison_terms', 'manufactured_j0_terms'};
png_size = [1757,1417; 1753,1418; 1753,1418; 1780,1418; 1753,1418; 1714,1429];
pdf_size = [424,343; 424,343; 424,343; 429,343; 424,343; 415,344];
assert(numel(figures) == numel(names), 'Expected six benchmark figures.');
for k = 1:numel(figures)
    drawnow;
    base_path = fullfile(output_dir, names{k});
    savefig(figures(k), [base_path, '.fig']);
    exportgraphics(figures(k), [base_path, '.png'], 'Resolution', 300, ...
        'Units', 'inches', 'Width', png_size(k,1)/300, 'Height', png_size(k,2)/300, ...
        'PreserveAspectRatio', 'off');
    exportgraphics(figures(k), [base_path, '.pdf'], 'ContentType', 'vector', ...
        'Units', 'points', 'Width', pdf_size(k,1), 'Height', pdf_size(k,2), ...
        'PreserveAspectRatio', 'off');
    fprintf('Saved figure %d/%d: %s\n', k, numel(figures), names{k});
end

assert(isequal(source_files,experiment_source_manifest(project_root)), ...
    'A source file changed during this run.');
disp(block_summary); disp(comparison_summary); disp(j0_summary);
fprintf('ODE results saved in %s\n',output_dir);
diary off

%% Local functions
function sim = run_newton_benchmark(model, alpha, sim_para)

comp_opts = sim_para.comp_opts;
budget_opts = sim_para.budget_opts;
F_bd_restart_opts = sim_para.restart_opts;
F_bd_restart_opts.verbose = sim_para.verbose;
single_opts = sim_para.single_opts;

h_list = sort(unique(sim_para.h_list(:).'), 'descend');
nf = numel(h_list);
timing_repeats = max(1, round(sim_para.timing_repeats));
h_reference = min(h_list);
t_reference = sim_para.t0:h_reference:sim_para.tfinal;
U_reference = model.exact(t_reference);
F_reference = model.forcing(t_reference);
runs = repmat(struct('h', [], 'time_opts', [], 'raw', [], ...
    'cmp', [], 'cmpinfo', [], 'weight_info', [], ...
    'block_defects', [], 'D_inf_block', [], 'D_inf_single', [], ...
    'time_weight', [], 'time_solve_fh', [], ...
    'time_fit_block', [], 'time_solve_block', [], ...
    'single', [], 'cmpinfo_single', [], ...
    'time_fit_single', [], 'time_solve_single', [], ...
    'time_history_fh', [], 'time_history_block', [], ...
    'time_history_single', [], 'F_bd_restart', []), nf, 1);
D_inf_single = nan(nf, 1);

if sim_para.verbose
    fprintf('\n============================================================\n');
    fprintf('Running reaction-aware operator-reuse Newton--GMRES ODE benchmark\n');
    fprintf('============================================================\n');
end

for k = 1:nf
    h = h_list(k);
    N = ceil((sim_para.tfinal - sim_para.t0)/h);
    stride = round(h / h_reference);
    reference_indices = 1:stride:size(U_reference, 2);
    Fforce = F_reference(:, reference_indices);
    Uexact = U_reference(:, reference_indices);
    if size(Uexact, 2) ~= N + 1
        error('The nested high-precision reference grid is inconsistent.');
    end
    weight_call = @() recover_manufactured_weights(alpha, h, N);
    [weight_result, weight_time_samples] = timed_repeated_call( ...
        weight_call, timing_repeats);
    time_weight = median(weight_time_samples);
    w = weight_result.w;
    weight_info = weight_result.info;

    raw_call = @() run_ode_be_solver( ...
        'BE-FH', w, model.u0, Fforce, Uexact, model.reaction, ...
        model.jacobian_action, model.jacobian_diagonal, ...
        h, N, sim_para.newton_opts);
    [raw, raw_time_samples] = timed_repeated_call(raw_call, timing_repeats);

    comp_opts_k = comp_opts;
    budget_opts_k = budget_opts;
    budget_opts_k.N = N;

    % Predict F_bd from the exact RHS; verify it on the SOE trajectory.
    F_exact = model.reaction(Uexact, Fforce);
    F_bd_initial = max(1, 2*max(vecnorm(F_exact, 2, 1)));
    F_bd = F_bd_initial;
    time_fit_block = 0;
    time_solve_block = 0;
    F_bd_restart_records = struct([]);
    for F_bd_attempt = 1:(F_bd_restart_opts.max_restarts + 1)
        comp_opts_k.maxF_override = F_bd;
        block_fit_call = @() VO_short_long_block_SOE( ...
            w, [], [], model.u0, [], ...
            h, comp_opts_k, budget_opts_k);
        [cmpinfo, block_fit_time_samples] = timed_repeated_call( ...
            block_fit_call, timing_repeats);
        fit_time_attempt = median(block_fit_time_samples);
        time_fit_block = time_fit_block + fit_time_attempt;

        block_call = @() run_ode_be_solver( ...
            'Block-BE-SOE', w, model.u0, Fforce, Uexact, model.reaction, ...
            model.jacobian_action, model.jacobian_diagonal, ...
            h, N, sim_para.newton_opts, cmpinfo);
        [cmp, block_time_samples] = timed_repeated_call( ...
            block_call, timing_repeats);
        solve_time_attempt = median(block_time_samples);
        time_solve_block = time_solve_block + solve_time_attempt;
        block_defects = compute_soe_defect_diagnostics( ...
            w, cmp.FU, cmpinfo, weight_info, cmp.step_residual, ...
            cmpinfo.tol_hist_abs, false);
        [F_bd_accepted, F_bd_next, restart_record] = ...
            soe_fbd_restart_control(block_defects, F_bd_attempt, ...
            F_bd_restart_opts);
        restart_record.time_fit = fit_time_attempt;
        restart_record.time_solve = solve_time_attempt;
        if isempty(F_bd_restart_records)
            F_bd_restart_records = restart_record;
        else
            F_bd_restart_records(end+1,1) = restart_record; %#ok<AGROW>
        end
        if F_bd_accepted
            break;
        end
        F_bd = F_bd_next;
    end
    F_bd_restart = struct( ...
        'initial_F_bd', F_bd_initial, ...
        'final_F_bd', block_defects.F_bd, ...
        'restart_count', numel(F_bd_restart_records) - 1, ...
        'growth_factor', F_bd_restart_opts.growth_factor, ...
        'max_restarts', F_bd_restart_opts.max_restarts, ...
        'attempts', F_bd_restart_records, ...
        'time_fit_total', time_fit_block, ...
        'time_solve_total', time_solve_block);
    cmpinfo.F_bd_restart = F_bd_restart;
    block_defects.F_bd_restart = F_bd_restart;
    F_bd = block_defects.F_bd;
    D_inf_block = max(vecnorm(cmp.U - raw.U, 2, 1));

    [Phi_fh_replay, fh_history_samples] = timed_repeated_call( ...
        @() replay_fh_history(w, raw.FU, raw.u0), timing_repeats);
    replay_error = max(vecnorm(Phi_fh_replay - raw.PhiHist, 2, 1));
    if replay_error > 1e3*eps(max(1, max(abs(raw.PhiHist(:)))))
        error('BE-FH history replay does not reproduce the solver history.');
    end
    [~, block_history_samples] = timed_repeated_call( ...
        @() replay_block_history(w, raw.FU, raw.u0, cmpinfo), ...
        timing_repeats);

    single_opts_k = single_opts;
    single_opts_k.maxF_override = F_bd;
    single_fit_call = @() VO_short_long_SOE( ...
        w, [], [], model.u0, [], ...
        h, single_opts_k, budget_opts_k);
    [cmpinfo_single, single_fit_time_samples] = timed_repeated_call( ...
        single_fit_call, timing_repeats);
    time_fit_single = median(single_fit_time_samples);
    if single_tail_fit_is_feasible( ...
            cmpinfo_single, single_opts.M0_candidates)
        single_call = @() run_ode_be_solver( ...
            'Single-BE-SOE', w, model.u0, Fforce, Uexact, ...
            model.reaction, model.jacobian_action, ...
            model.jacobian_diagonal, h, N, ...
            sim_para.newton_opts, cmpinfo_single);
        [single, single_time_samples] = timed_repeated_call( ...
            single_call, timing_repeats);
        time_solve_single = median(single_time_samples);
        D_inf_single(k) = max(vecnorm(single.U - raw.U, 2, 1));
        [~, single_history_samples] = timed_repeated_call( ...
            @() replay_single_history(w, raw.FU, raw.u0, ...
            cmpinfo_single), timing_repeats);
    else
        single = [];
        time_solve_single = NaN;
        single_history_samples = nan(timing_repeats, 1);
        fprintf(['  single-tail fit infeasible at h=%.6e ', ...
            '(M0=%d, Rmax=%d); time stepping skipped.\n'], ...
            h, single_opts.M0_candidates, single_opts.Rmax);
    end
    time_solve_fh = median(raw_time_samples);
    runs(k).h = h;
    runs(k).time_opts = struct('t0', sim_para.t0, ...
        'tfinal', sim_para.tfinal, 'h', h);
    runs(k).raw = raw;
    runs(k).cmp = cmp;
    runs(k).cmpinfo = cmpinfo;
    runs(k).weight_info = weight_info;
    runs(k).block_defects = block_defects;
    runs(k).D_inf_block = D_inf_block;
    runs(k).D_inf_single = D_inf_single(k);
    runs(k).time_weight = time_weight;
    runs(k).time_solve_fh = time_solve_fh;
    runs(k).time_fit_block = time_fit_block;
    runs(k).time_solve_block = time_solve_block;
    runs(k).single = single;
    runs(k).cmpinfo_single = cmpinfo_single;
    runs(k).time_fit_single = time_fit_single;
    runs(k).time_solve_single = time_solve_single;
    runs(k).time_history_fh = median(fh_history_samples);
    runs(k).time_history_block = median(block_history_samples);
    runs(k).time_history_single = median(single_history_samples);
    runs(k).F_bd_restart = F_bd_restart;
end

sim = struct();
sim.model_name = model.name;
sim.alpha = alpha;
sim.time_opts = struct('t0',sim_para.t0,'tfinal',sim_para.tfinal,'h_list',sim_para.h_list);
sim.comp_opts = comp_opts;
sim.budget_opts = budget_opts;
sim.newton_options = sim_para.newton_opts;
sim.h_list = h_list(:);
sim.runs = runs;
sim.timing_repeats = timing_repeats;
sim.scaling = build_scaling_summary(sim);
sim.j0_study = run_j0_study( ...
    sim, model, sim_para, comp_opts, single_opts);

end

function result = recover_manufactured_weights(alpha, h, N)

[w, info] = CQ_weights_VO_Scarpi_2new( ...
    alpha(1), alpha(2), alpha(3), h, N, 'BE');
result = struct('w', w(:), 'info', info);

end

function [out, samples] = timed_repeated_call(callable, repeat_count)

samples = zeros(repeat_count, 1);
for repeat_index = 1:repeat_count
    time_start = tic;
    out = callable();
    samples(repeat_index) = toc(time_start);
end

end

function PhiHist = replay_fh_history(w, FU, u0)

N = numel(w) - 1;
PhiHist = zeros(numel(u0), N);
for n = 1:N
    PhiHist(:,n) = u0 + FU(:,n:-1:1)*w(2:n+1);
end

end

function PhiHist = replay_block_history(w, FU, u0, cmpinfo)

N = numel(w) - 1;
nx = numel(u0);
Ms = cmpinfo.Ms;
blocks_cmp = cmpinfo.blocks_cmp;
blocks_exact = cmpinfo.blocks_exact;
cmp_L = [blocks_cmp.L];
cmp_U = [blocks_cmp.U];
cmp_rank = [blocks_cmp.R];
cmp_rank_sum = sum(cmp_rank);
cmp_offsets = cumsum([1, cmp_rank]);
cmp_offsets(end) = [];
cmp_a = zeros(cmp_rank_sum, 1);
cmp_z = zeros(cmp_rank_sum, 1);
cmp_zL = zeros(cmp_rank_sum, 1);
cmp_zU1 = zeros(cmp_rank_sum, 1);
for j = 1:numel(blocks_cmp)
    idx = cmp_offsets(j):(cmp_offsets(j) + cmp_rank(j) - 1);
    cmp_a(idx) = blocks_cmp(j).a(:);
    cmp_z(idx) = blocks_cmp(j).z(:);
    cmp_zL(idx) = blocks_cmp(j).zL(:);
    cmp_zU1(idx) = blocks_cmp(j).zU1(:);
end
cmp_state = zeros(nx, cmp_rank_sum);
if ~isempty(blocks_cmp)
    rank_owner = repelem(1:numel(blocks_cmp), cmp_rank);
    boundary_map = sparse( ...
        [rank_owner, numel(blocks_cmp) + rank_owner], ...
        [1:cmp_rank_sum, 1:cmp_rank_sum], ...
        [cmp_zL.', -cmp_zU1.'], ...
        2*numel(blocks_cmp), cmp_rank_sum);
else
    boundary_map = sparse(0, 0);
end

exact_L = [blocks_exact.L];
exact_U = [blocks_exact.U];
num_exact_terms = sum(exact_U - exact_L + 1);
direct_lags = zeros(1, Ms + num_exact_terms);
direct_lags(1:Ms) = 1:Ms;
next_direct = Ms;
for j = 1:numel(blocks_exact)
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
FU = [FU(:,1:N+1), zeros(nx,1)];
PhiHist = zeros(nx, N);
for n = 1:N
    num_direct = direct_count_by_step(n);
    active_lags = direct_lags(1:num_direct);
    direct_part = FU(:,n-active_lags+1) ...
        * direct_weights(1:num_direct);

    fin_columns = n - cmp_L + 1;
    fin_columns(fin_columns < 1) = zero_history_column;
    fout_columns = n - cmp_U;
    fout_columns(fout_columns < 1) = zero_history_column;
    boundary_values = FU(:,[fin_columns, fout_columns]);
    cmp_state = bsxfun(@times, cmp_state, cmp_z.') ...
        + boundary_values*boundary_map;
    PhiHist(:,n) = u0 + direct_part + cmp_state*cmp_a;
end

end

function PhiHist = replay_single_history(w, FU, u0, cmpinfo)

N = numel(w) - 1;
nx = numel(u0);
M0 = cmpinfo.M0;
a = cmpinfo.fit.a(:);
z = cmpinfo.fit.z(:).';
q_tail = zeros(nx, numel(a));
PhiHist = zeros(nx, N);
for n = 1:N
    short_count = min(n, M0);
    short_part = FU(:,n:-1:n-short_count+1)*w(2:short_count+1);
    if n > M0
        q_tail = bsxfun(@times, q_tail, z) + FU(:,n-M0)*z;
        tail_part = q_tail*a;
    else
        tail_part = zeros(nx, 1);
    end
    PhiHist(:,n) = u0 + short_part + tail_part;
end

end

function scaling = build_scaling_summary(sim)

count = numel(sim.runs);
scaling = struct();
fields = {'N', 'tau_hist', 'tail_mass', 'F_bd', 'epsilon_rel', ...
    'rank_scale', 'block_count_cmp', 'block_count_ucmp', ...
    'block_rank_sum', 'block_rank_max', 'block_uncompressed_terms', ...
    'block_work_terms', 'block_normalized_work', ...
    'single_rank', 'single_effective_terms', 'single_feasible', ...
    'D_inf_block', 'D_inf_single', 'time_weight', ...
    'time_fit_block', 'time_solve_fh', 'time_solve_block', ...
    'time_fit_single', 'time_solve_single', ...
    'time_history_fh', 'time_history_block', 'time_history_single', ...
    'speedup_history_block', 'speedup_history_single', ...
    'time_total_fh', 'time_total_block', 'time_total_single', ...
    'speedup_total_block', 'speedup_total_single', ...
    'work_fh', 'work_block', 'work_speedup_block'};
for field_index = 1:numel(fields)
    scaling.(fields{field_index}) = nan(count, 1);
end

for k = 1:count
    run = sim.runs(k);
    cmpinfo = run.cmpinfo;
    N = numel(run.raw.t) - 1;
    tail_mass = sum(abs(run.raw.w(cmpinfo.Ms + 2:end)));
    rank_scale = 1 + log( ...
        max(cmpinfo.F_norm_bound * tail_mass / cmpinfo.tol_hist_abs, 1));
    block_scale = 1 + log2(max(N / (cmpinfo.Ms + 1), 1));
    if isempty(cmpinfo.blocks_cmp)
        rank_max = 0;
    else
        rank_max = max([cmpinfo.blocks_cmp.R]);
    end

    scaling.N(k) = N;
    scaling.tau_hist(k) = cmpinfo.tol_hist_abs;
    scaling.tail_mass(k) = tail_mass;
    scaling.F_bd(k) = cmpinfo.F_norm_bound;
    scaling.epsilon_rel(k) = cmpinfo.tol_hist_abs / ...
        max(cmpinfo.F_norm_bound * tail_mass, realmin);
    scaling.rank_scale(k) = rank_scale;
    scaling.block_count_cmp(k) = cmpinfo.block_count_cmp;
    scaling.block_count_ucmp(k) = cmpinfo.block_count_exact;
    scaling.block_rank_sum(k) = cmpinfo.R_total;
    scaling.block_rank_max(k) = rank_max;
    scaling.block_uncompressed_terms(k) = cmpinfo.exact_tail_terms;
    scaling.block_work_terms(k) = cmpinfo.cost;
    scaling.block_normalized_work(k) = cmpinfo.cost / ...
        (block_scale * rank_scale);
    scaling.D_inf_block(k) = run.D_inf_block;
    scaling.D_inf_single(k) = run.D_inf_single;
    scaling.time_weight(k) = run.time_weight;
    scaling.time_fit_block(k) = run.time_fit_block;
    scaling.time_solve_fh(k) = run.time_solve_fh;
    scaling.time_solve_block(k) = run.time_solve_block;
    scaling.time_fit_single(k) = run.time_fit_single;
    scaling.time_solve_single(k) = run.time_solve_single;
    scaling.time_history_fh(k) = run.time_history_fh;
    scaling.time_history_block(k) = run.time_history_block;
    scaling.time_history_single(k) = run.time_history_single;
    scaling.speedup_history_block(k) = ...
        run.time_history_fh / run.time_history_block;
    scaling.time_total_fh(k) = run.time_weight + run.time_solve_fh;
    scaling.time_total_block(k) = run.time_weight + ...
        run.time_fit_block + run.time_solve_block;
    scaling.speedup_total_block(k) = ...
        scaling.time_total_fh(k) / scaling.time_total_block(k);
    scaling.work_fh(k) = N * (N + 1) / 2;
    scaling.work_block(k) = block_history_work(N, cmpinfo);
    scaling.work_speedup_block(k) = ...
        scaling.work_fh(k) / scaling.work_block(k);

    single_info = run.cmpinfo_single;
    single_ok = ~isempty(run.single) && ~isempty(single_info) ...
        && isfinite(single_info.cost) && ~isempty(single_info.fit.a);
    scaling.single_feasible(k) = double(single_ok);
    if single_ok
        scaling.single_rank(k) = single_info.R;
        scaling.single_effective_terms(k) = single_info.cost;
        scaling.speedup_history_single(k) = ...
            run.time_history_fh / run.time_history_single;
        scaling.time_total_single(k) = run.time_weight + ...
            run.time_fit_single + run.time_solve_single;
        scaling.speedup_total_single(k) = ...
            scaling.time_total_fh(k) / scaling.time_total_single(k);
    end
end

end

function work = block_history_work(N, cmpinfo)

J0 = cmpinfo.Ms;
work = N * J0 - J0 * (J0 - 1) / 2 + N * cmpinfo.R_total;
for block = reshape(cmpinfo.blocks_exact, 1, [])
    width = block.U - block.L + 1;
    work = work + width * (width + 1) / 2 + (N - block.U) * width;
end

end

function study = run_j0_study( ...
    sim, model, sim_para, block_template, single_template)

J0_values = sim_para.j0_values(:).';
N_values = sim_para.j0_study_N(:).';
nN = numel(N_values);
nJ = numel(J0_values);
study = struct();
study.N = N_values;
study.J0 = J0_values;
study.timing_repeats = sim_para.timing_repeats;
study.block_info = cell(nN, nJ);
study.single_info = cell(nN, nJ);
study.block_runs = cell(nN, nJ);
study.single_runs = cell(nN, nJ);
study.block_defects = cell(nN, nJ);
study.F_bd_restart = cell(nN, nJ);
fields = {'block_feasible', 'single_feasible', ...
    'D_inf_block', 'D_inf_single', ...
    'block_rank_sum', 'block_rank_max', 'single_rank', ...
    'block_compressed_blocks', 'block_uncompressed_blocks', ...
    'block_uncompressed_terms', ...
    'block_work_terms', 'single_effective_terms', ...
    'block_fit_ratio', 'single_fit_ratio', ...
    'time_total_block', 'time_total_single', ...
    'speedup_total_block', 'speedup_total_single'};
for field_index = 1:numel(fields)
    study.(fields{field_index}) = nan(nN, nJ);
end

for iN = 1:nN
    base_index = find(arrayfun( ...
        @(run) numel(run.raw.t) - 1, sim.runs) == N_values(iN), 1);
    if isempty(base_index)
        error('The J0 study requires N=%d in the main grid.', N_values(iN));
    end
    base = sim.runs(base_index);
    h = base.h;
    N = N_values(iN);
    tau_hist = base.cmpinfo.tol_hist_abs;
    restart_opts = struct( ...
        'growth_factor', base.F_bd_restart.growth_factor, ...
        'max_restarts', base.F_bd_restart.max_restarts, ...
        'verbose', sim_para.verbose);
    budget = struct('mode', 'absolute', 'value', tau_hist);
    time_fh = base.time_weight + base.time_solve_fh;

    for iJ = 1:nJ
        J0 = J0_values(iJ);
        F_bd = base.F_bd_restart.initial_F_bd;
        if J0 == base.cmpinfo.Ms
            block_info = base.cmpinfo;
            block = base.cmp;
            block_fit_time = base.time_fit_block;
            block_solve_time = base.time_solve_block;
            block_defects = base.block_defects;
            block_restart = base.F_bd_restart;
            single_info = base.cmpinfo_single;
            single = base.single;
            single_fit_time = base.time_fit_single;
            single_solve_time = base.time_solve_single;
        else
            block_opts = block_template;
            block_opts.Ms = J0;
            F_bd_initial = F_bd;
            block_fit_time = 0;
            block_solve_time = 0;
            block_defects = [];
            restart_records = struct([]);
            for attempt = 1:(restart_opts.max_restarts + 1)
                block_opts.maxF_override = F_bd;
                block_fit_call = @() VO_short_long_block_SOE( ...
                    base.raw.w, [], [], model.u0, [], h, block_opts, budget);
                [block_info, fit_time_samples] = timed_repeated_call( ...
                    block_fit_call, sim_para.timing_repeats);
                fit_time_attempt = median(fit_time_samples);
                block_fit_time = block_fit_time + fit_time_attempt;
                block_solve_call = @() run_ode_be_solver( ...
                    'Block-BE-SOE', base.raw.w, model.u0, ...
                    base.raw.Fforce, base.raw.Uexact, model.reaction, ...
                    model.jacobian_action, model.jacobian_diagonal, h, N, ...
                    sim_para.newton_opts, block_info);
                [block, solve_time_samples] = timed_repeated_call( ...
                    block_solve_call, sim_para.timing_repeats);
                solve_time_attempt = median(solve_time_samples);
                block_solve_time = block_solve_time + solve_time_attempt;
                block_defects = compute_soe_defect_diagnostics( ...
                    base.raw.w, block.FU, block_info, base.weight_info, ...
                    block.step_residual, tau_hist, false);
                [accepted, next_F_bd, restart_record] = ...
                    soe_fbd_restart_control(block_defects, attempt, restart_opts);
                restart_record.time_fit = fit_time_attempt;
                restart_record.time_solve = solve_time_attempt;
                if isempty(restart_records)
                    restart_records = restart_record;
                else
                    restart_records(end+1,1) = restart_record; %#ok<AGROW>
                end
                if accepted
                    break;
                end
                F_bd = next_F_bd;
            end
            block_restart = struct( ...
                'initial_F_bd', F_bd_initial, ...
                'final_F_bd', F_bd, ...
                'restart_count', numel(restart_records) - 1, ...
                'growth_factor', restart_opts.growth_factor, ...
                'max_restarts', restart_opts.max_restarts, ...
                'attempts', restart_records, ...
                'time_fit_total', block_fit_time, ...
                'time_solve_total', block_solve_time);
            block_info.F_bd_restart = block_restart;
            block_defects.F_bd_restart = block_restart;

            single_opts = single_template;
            single_opts.M0_candidates = J0;
            single_opts.maxF_override = F_bd;
            single_fit_call = @() VO_short_long_SOE( ...
                base.raw.w, [], [], model.u0, [], h, ...
                single_opts, budget);
            [single_info, single_fit_samples] = timed_repeated_call( ...
                single_fit_call, sim_para.timing_repeats);
            single_fit_time = median(single_fit_samples);
            if single_tail_fit_is_feasible(single_info, J0)
                single_solve_call = @() run_ode_be_solver( ...
                    'Single-BE-SOE', base.raw.w, model.u0, ...
                    base.raw.Fforce, base.raw.Uexact, ...
                    model.reaction, model.jacobian_action, ...
                    model.jacobian_diagonal, h, N, ...
                    sim_para.newton_opts, single_info);
                [single, single_solve_samples] = timed_repeated_call( ...
                    single_solve_call, sim_para.timing_repeats);
                single_solve_time = median(single_solve_samples);
            else
                single = [];
                single_solve_time = NaN;
            end
        end

        study.block_info{iN,iJ} = block_info;
        study.single_info{iN,iJ} = single_info;
        study.block_runs{iN,iJ} = block;
        study.single_runs{iN,iJ} = single;
        study.block_defects{iN,iJ} = block_defects;
        study.F_bd_restart{iN,iJ} = block_restart;
        block_ok = ~isempty(block) ...
            && ~isempty(block_defects) && block_defects.dual_certified;
        single_ok = ~isempty(single) ...
            && single_tail_fit_is_feasible(single_info, J0);
        study.block_feasible(iN,iJ) = block_ok;
        study.single_feasible(iN,iJ) = single_ok;
        study.block_rank_sum(iN,iJ) = block_info.R_total;
        study.block_rank_max(iN,iJ) = max([0, block_info.blocks_cmp.R]);
        study.block_compressed_blocks(iN,iJ) = block_info.block_count_cmp;
        study.block_uncompressed_blocks(iN,iJ) = block_info.block_count_exact;
        study.block_uncompressed_terms(iN,iJ) = block_info.exact_tail_terms;
        study.block_work_terms(iN,iJ) = block_info.cost;
        study.block_fit_ratio(iN,iJ) = ...
            block_info.hist_bound / tau_hist;
        if block_ok
            study.D_inf_block(iN,iJ) = ...
                max(vecnorm(block.U - base.raw.U, 2, 1));
            study.time_total_block(iN,iJ) = base.time_weight ...
                + block_fit_time + block_solve_time;
            study.speedup_total_block(iN,iJ) = ...
                time_fh / study.time_total_block(iN,iJ);
        end
        if single_ok
            study.single_rank(iN,iJ) = single_info.R;
            study.single_effective_terms(iN,iJ) = single_info.cost;
            study.single_fit_ratio(iN,iJ) = ...
                single_info.hist_bound / tau_hist;
            study.D_inf_single(iN,iJ) = ...
                max(vecnorm(single.U - base.raw.U, 2, 1));
            study.time_total_single(iN,iJ) = base.time_weight ...
                + single_fit_time + single_solve_time;
            study.speedup_total_single(iN,iJ) = ...
                time_fh / study.time_total_single(iN,iJ);
        end
    end
end

end

function out = run_ode_be_solver(name, w, u0, Fforce, Uexact, ...
    reaction_fun, jacobian_action, jacobian_diagonal, ...
    h, N, newton_opts, cmpinfo)

if nargin < 12
    cmpinfo = [];
end
out = be_cq_ode(name, w, u0, Fforce, reaction_fun, jacobian_action, ...
    jacobian_diagonal, h, N, newton_opts, cmpinfo);
Err = out.U - Uexact;
err_time_l2 = vecnorm(Err, 2, 1);
out.Uexact = Uexact;
out.err = Err;
out.err_inf = max(err_time_l2);
out.err_l2 = sqrt(h*sum(err_time_l2(2:end).^2));

end

function feasible = single_tail_fit_is_feasible(cmpinfo_single, M0_fixed)

feasible = isfinite(cmpinfo_single.cost) ...
    && cmpinfo_single.M0 == M0_fixed ...
    && ~isempty(cmpinfo_single.fit.a);

end

function bench = compute_benchmark_results(sim)

nf = numel(sim.h_list);
raw_err_l2 = zeros(nf, 1);
cmp_err_l2 = zeros(nf, 1);
single_err_l2 = nan(nf, 1);

for k = 1:nf
    raw_err_l2(k) = sim.runs(k).raw.err_l2;
    cmp_err_l2(k) = sim.runs(k).cmp.err_l2;
    single = sim.runs(k).single;
    if ~isempty(single)
        single_err_l2(k) = single.err_l2;
    end
end

bench = struct('sim', sim, ...
    'raw_err_l2', raw_err_l2, ...
    'cmp_err_l2', cmp_err_l2, ...
    'single_err_l2', single_err_l2, ...
    'raw_order_l2', convergence_order(sim.h_list, raw_err_l2), ...
    'cmp_order_l2', convergence_order(sim.h_list, cmp_err_l2), ...
    'single_order_l2', convergence_order(sim.h_list, single_err_l2));

end

function [model, alpha] = benchmark_model(sim_para)

talbot_nodes = sim_para.talbot_nodes;
exact_type = validatestring(sim_para.exact_type, {'mixed','exponential'});
alpha = sim_para.alpha;
alpha1 = alpha(1); alpha2 = alpha(2); c = alpha(3);
n_odes = sim_para.n_odes;
idx = (0:n_odes-1).';
u0 = sim_para.u0_coeff(1) + sim_para.u0_coeff(2)*idx;
Cons = sim_para.Cons_coeff(1) + sim_para.Cons_coeff(2)*idx;
Aamp = sim_para.Aamp_coeff(1) + sim_para.Aamp_coeff(2)*idx;
omega = sim_para.omega;
Rcoef = diag(logspace(sim_para.lambda_exponents(1), sim_para.lambda_exponents(2), n_odes));

model = struct();
model.exact_type = exact_type;
switch exact_type
    case 'mixed'
        model.name = 'Scarpi mixed q1/exponential exact-solution benchmark';
        model.u0 = u0;
        model.exact = @mixed_exact;
        model.forcing = @mixed_forcing;
    case 'exponential'
        model.name = 'Scarpi exponential exact-solution benchmark';
        model.u0 = Aamp;
        model.exact = @exact_solution;
        model.forcing = @forcing;
end
model.reaction = @(u, f) -Rcoef*u - u.^3 + f;
model.jacobian_action = @(u, v) -Rcoef*v - 3*u(:).^2.*v;
model.jacobian_diagonal = @(u) -diag(Rcoef) - 3*u(:).^2;

    function Uexact = mixed_exact(t)
        trow = t(:).';
        q1 = scarpi_values( ...
            'q1', trow, alpha1, alpha2, c, [], talbot_nodes);
        Uexact = repmat(u0, 1, numel(trow)) ...
            + Cons*q1(:).' + Aamp*(exp(-omega*trow) - 1);
    end

    function Fforce = mixed_forcing(t)
        trow = t(:).';
        Uexact = mixed_exact(trow);
        qomega = scarpi_values( ...
            'qomega', trow, alpha1, alpha2, c, omega, talbot_nodes);
        Dscarpi = repmat(Cons, 1, numel(trow)) - omega*Aamp*qomega(:).';
        Fforce = Dscarpi + Rcoef*Uexact + Uexact.^3;
    end

    function Uexact = exact_solution(t)
        Uexact = Aamp * exp(-omega*t(:).');
    end

    function Fforce = forcing(t)
        trow = t(:).';
        Uexact = exact_solution(trow);
        qomega = scarpi_values( ...
            'qomega', trow, alpha1, alpha2, c, omega, talbot_nodes);
        Fforce = -omega*Aamp*qomega(:).' + Rcoef*Uexact + Uexact.^3;
    end

end

function q = scarpi_values(kind, t, alpha1, alpha2, c, omega, talbot_nodes)

sz = size(t);
tcol = t(:);
q = zeros(size(tcol));
idx = tcol > 0;

if any(idx)
    q(idx) = scarpi_talbot_inverse(kind, ...
        tcol(idx), alpha1, alpha2, c, omega, talbot_nodes);
end

q = reshape(q, sz);

end

function print_benchmark_summary(bench)

sim = bench.sim;
fprintf('\nManufactured-system results:\n');
fprintf('  %8s  %12s  %7s  %12s  %7s  %12s\n', ...
    'N', 'FH E2', 'rate', 'Block E2', 'rate', 'Dinf Block');
for k = 1:numel(sim.h_list)
    N = numel(sim.runs(k).raw.t) - 1;
    fprintf('  %8d  %12.5e  %7s  %12.5e  %7s  %12.5e\n', ...
        N, bench.raw_err_l2(k), format_rate(bench.raw_order_l2(k)), ...
        bench.cmp_err_l2(k), format_rate(bench.cmp_order_l2(k)), ...
        sim.runs(k).D_inf_block);
end
finest = sim.runs(end);
fprintf('  finest-grid history error / tau_hist = %.5e\n', ...
    finest.block_defects.epsilon_hist / finest.block_defects.tau_hist);
fprintf('  finest-grid F_bd restarts / final F_bd = %d / %.6e\n', ...
    finest.F_bd_restart.restart_count, finest.F_bd_restart.final_F_bd);

end

function text = format_rate(rate)

if isnan(rate)
    text = '--';
else
    text = sprintf('%.3f', rate);
end

end

function order = convergence_order(h, err)

h = h(:);
err = err(:);
order = nan(size(err));

for k = 2:numel(err)
    if err(k) > 0 && err(k-1) > 0
        order(k) = log(err(k-1) / err(k)) / log(h(k-1) / h(k));
    end
end

end

function [block_summary, comparison_summary, j0_summary] = summary_tables(bench)
sim = bench.sim;
scaling = sim.scaling;
study = sim.j0_study;
N = scaling.N;
single_effective_lower_bound = sim.comp_opts.Ms + bench.config.single_opts.Rmax;
[J_grid, N_grid] = meshgrid(study.J0, study.N);
block_summary = table(N, sim.h_list, scaling.tau_hist, ...
    bench.raw_err_l2, bench.raw_order_l2, ...
    bench.cmp_err_l2, bench.cmp_order_l2, scaling.D_inf_block, ...
    scaling.block_count_cmp, scaling.block_count_ucmp, ...
    scaling.block_rank_sum, scaling.block_rank_max, ...
    scaling.block_uncompressed_terms, scaling.block_work_terms, ...
    scaling.time_history_fh, scaling.time_history_block, ...
    scaling.time_total_fh, scaling.time_total_block, ...
    scaling.time_weight, scaling.time_fit_block, ...
    scaling.time_solve_fh, scaling.time_solve_block, ...
    scaling.speedup_history_block, scaling.speedup_total_block, ...
    scaling.work_speedup_block, ...
    'VariableNames', {'N', 'h', 'tau_hist', 'FH_E2', 'FH_rate', ...
    'Block_E2', 'Block_rate', 'D_inf_Block', ...
    'Block_count_compressed', 'Block_count_uncompressed', ...
    'Block_rank_sum', 'Block_rank_max', 'Block_uncompressed_terms', ...
    'K_work', 'time_history_FH', ...
    'time_history_Block', 'time_total_FH', 'time_total_Block', ...
    'time_weight', 'time_fit_Block', 'time_solve_FH', 'time_solve_Block', ...
    'speedup_history_Block', 'speedup_total_Block', ...
    'speedup_history_operations'});

comparison_summary = table(N, repmat(sim.comp_opts.Ms, numel(N), 1), ...
    scaling.tau_hist, scaling.D_inf_block, scaling.D_inf_single, ...
    scaling.block_rank_sum, repmat(bench.config.single_opts.Rmax, numel(N), 1), ...
    scaling.single_rank, ...
    scaling.block_work_terms, scaling.single_effective_terms, ...
    repmat(single_effective_lower_bound, numel(N), 1), ...
    logical(scaling.single_feasible), ...
    scaling.speedup_history_block, scaling.speedup_history_single, ...
    scaling.speedup_total_block, scaling.speedup_total_single, ...
    'VariableNames', {'N', 'J0', 'tau_hist', 'D_inf_Block', ...
    'D_inf_Single', 'Block_rank_sum', 'Single_rank_budget', ...
    'Single_rank', 'K_work', ...
    'Single_effective_terms', 'Single_effective_lower_bound', ...
    'Single_feasible', 'speedup_history_Block', ...
    'speedup_history_Single', 'speedup_total_Block', ...
    'speedup_total_Single'});

j0_summary = table(N_grid(:), J_grid(:), ...
    logical(study.block_feasible(:)), logical(study.single_feasible(:)), ...
    study.D_inf_block(:), study.D_inf_single(:), ...
    study.block_rank_sum(:), repmat(bench.config.single_opts.Rmax, numel(J_grid), 1), ...
    study.single_rank(:), ...
    study.block_work_terms(:), study.single_effective_terms(:), ...
    J_grid(:) + bench.config.single_opts.Rmax, ...
    study.block_compressed_blocks(:), study.block_uncompressed_blocks(:), ...
    study.block_uncompressed_terms(:), ...
    study.block_fit_ratio(:), study.single_fit_ratio(:), ...
    'VariableNames', {'N', 'J0', 'Block_feasible', 'Single_feasible', ...
    'D_inf_Block', 'D_inf_Single', 'Block_rank_sum', ...
    'Single_rank_budget', 'Single_rank', ...
    'K_work', 'Single_effective_terms', ...
    'Single_effective_lower_bound', ...
    'Block_count_compressed', 'Block_count_uncompressed', ...
    'Block_uncompressed_terms', 'Block_fit_ratio', ...
    'Single_fit_ratio'});

end

function diagnostics = run_diagnostics(sim)
main = repmat(struct('N', [], 'h', [], 'weight_recovery', [], ...
    'block_certificate', [], 'restart', []), numel(sim.runs), 1);
for k = 1:numel(sim.runs)
    run = sim.runs(k);
    main(k).N = sim.scaling.N(k);
    main(k).h = run.h;
    main(k).weight_recovery = run.weight_info;
    main(k).block_certificate = run.block_defects;
    main(k).restart = run.F_bd_restart;
end
diagnostics = struct('main', main, 'j0_study', ...
    rmfield(sim.j0_study, {'block_runs', 'single_runs','block_info','single_info'}), ...
    'max_scaled_trajectory_discrepancy', ...
    max(sqrt(sim.time_opts.tfinal)*sim.scaling.D_inf_block ./ ...
    arrayfun(@(run) run.raw.err_l2, sim.runs)));
end

function write_table1_rows(path, table1)
% Parentheses contain the BE-FH/Block time ratio.
fid = fopen(path, 'w');
assert(fid >= 0, 'Cannot write %s.', path);
cleanup = onCleanup(@() fclose(fid));
for k = 1:height(table1)
    if isnan(table1.FH_rate(k))
        fh_rate = '--';
        block_rate = '--';
    else
        fh_rate = sprintf('%.3f', table1.FH_rate(k));
        block_rate = sprintf('%.3f', table1.Block_rate(k));
    end
    row = sprintf(['%d & \\(%s\\) (%s) & \\(%s\\) (%s) ', ...
        '& \\(%s\\) & %.3f/%.3f (%.3f)'], ...
        table1.N(k), latex_scientific(table1.FH_E2(k), 3), fh_rate, ...
        latex_scientific(table1.Block_E2(k), 3), block_rate, ...
        latex_scientific(table1.D_inf_Block(k), 2), ...
        table1.time_total_FH(k), table1.time_total_Block(k), ...
        table1.time_total_FH(k)/table1.time_total_Block(k));
    fprintf(fid, '%s%s\n', row, '\\');
end
end

function text = latex_scientific(value, digits)
power = floor(log10(abs(value)));
text = [sprintf('%.*f', digits, value/10^power), ...
    '{\times}10^{', sprintf('%d', power), '}'];
end
