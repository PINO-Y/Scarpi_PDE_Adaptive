%EXPERIMENT_FHN FitzHugh-Nagumo experiments.
%% Parameters
sim_para = struct('model','fhn');
sim_para.alpha = [0.6,0.9,1e-1];
sim_para.betas = [1.6,1.8,2];
sim_para.grid = [128,128];
sim_para.domain = [1,1];
sim_para.t0 = 0;
sim_para.tfinal = 1000;
sim_para.h = 2^-3;
sim_para.run_single = false;
sim_para.params = struct('Du',1e-5,'Dv',1e-8,'epsilon',1e-2, ...
    'beta',0.5,'gamma',1,'sigma',0,'a',0.1);
sim_para.initial_u = 1;
sim_para.initial_v = 0.1;
sim_para.smoothing_sigma = 0.5;
sim_para.F_bd_floor = 0.1;
sim_para.F_bd_initial = [];
sim_para.comp_opts = struct('Rmax',20,'Rmin_block',5,'Ms',64,'Bmin',2, ...
    'beta_minus',0.1,'beta_plus',1,'weight_type','hybrid','lambda_reg',1e-14, ...
    'compute_tail_diagnostics',false,'verbose',false);
sim_para.single_opts = struct('Rmin',1,'Rmax',20,'bmin',1e-4,'bmax',2, ...
    'weight_type','hybrid','lambda_reg',1e-14,'M0_candidates',64, ...
    'compute_tail_diagnostics',false,'verbose',false);
sim_para.budget_opts = struct('mode','hp','p',1,'Chp',1e-3);
sim_para.newton_opts = struct('rtol',1e-10,'atol',1e-12,'max_newton',30, ...
    'eta_max',0.1,'eta_min',1e-6,'eta_gamma',0.9, ...
    'linear_tol_factor',0.1,'gmres_restart',30,'gmres_max_iterations',300, ...
    'armijo_c1',1e-4,'backtrack_factor',0.5,'max_backtrack',40);
sim_para.restart_opts = struct('growth_factor',2,'max_restarts',3,'verbose',true);
sim_para.newton_opts.reaction_shift = true;
sim_para.newton_opts.preconditioner_det_tol = 1e-12;
output_name = 'fhn';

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

%% Experiments
summary_rows=struct([]);
for beta=sim_para.betas
    sim_para.beta=beta; sim_para.run_reference=true;
    prefix=sprintf('fhn_beta%02d',round(10*beta));
    sim=run_fhn_case(sim_para);
    assert(sim.defect_diagnostics.dual_certified);
    result=compact_pde_result(sim,sim_para.model,beta);
    metadata.configuration=sim.config; metadata.finished_at=char(datetime('now'));
    metadata.timing_definition='One run; Block fitting and restarted solves included; shared CQ recovery and certificates excluded.';
    save(fullfile(output_dir,[prefix,'_comparison.mat']),'result','metadata','-v7');
    writelines(jsonencode(result.defect_diagnostics,'PrettyPrint',true),fullfile(output_dir,[prefix,'_diagnostics.json']));
    row=struct('group','comparison','beta',beta,'N',numel(result.time)-1, ...
        'h',result.h,'F_bd_initial',result.F_bd_restart.initial_F_bd, ...
        'F_bd_final',result.F_bd_restart.final_F_bd, ...
        'tau_hist',result.cmpinfo.tol_hist_abs,'compressed_blocks',result.cmpinfo.block_count_cmp, ...
        'rank_sum',result.cmpinfo.R_total,'uncompressed_terms',result.cmpinfo.exact_tail_terms, ...
        'K_work',result.cmpinfo.cost,'time_fit',result.cpu_setup,'time_Block_solve',result.soe.cpu_total, ...
        'time_Block_total',result.cpu_setup+result.soe.cpu_total, ...
        'time_FH',NaN,'D_infty',NaN,'speedup',NaN, ...
        'restarts',result.F_bd_restart.restart_count,'chi_F',result.defect_diagnostics.chi_F, ...
        'design_bound',result.defect_diagnostics.design_bound, ...
        'posteriori_bound',result.defect_diagnostics.posteriori_bound, ...
        'epsilon_hist',result.defect_diagnostics.epsilon_hist, ...
        'epsilon_weight',result.defect_diagnostics.epsilon_weight, ...
        'epsilon_alg',result.defect_diagnostics.epsilon_alg);
    if ~isempty(result.raw)
        row.time_FH=result.raw.cpu_total; row.D_infty=max(result.defect_l2);
        row.speedup=row.time_FH/row.time_Block_total;
    end
    if isempty(summary_rows), summary_rows=row; else, summary_rows(end+1)=row; end %#ok<SAGROW>
    clear sim;
    %% Figures
    case_figures=gobjects(0); figure_names={};
    nx=result.grid(1); ny=result.grid(2);
    [X,Y]=ndgrid((0:nx-1)*result.domain(1)/nx,(0:ny-1)*result.domain(2)/ny);
    fig=figure('Color','w','Position',[100,100,650,550]);
    surf(X,Y,result.final_v,'EdgeColor','none'); view(2); axis equal tight; colorbar;
    xlabel('$x$','Interpreter','latex'); ylabel('$y$','Interpreter','latex');
    title(sprintf('$v(x,y,T)$, $\\beta=%.1f$',beta),'Interpreter','latex');
    case_figures(end+1)=fig; figure_names{end+1}=[prefix,'_solution'];
    fig=figure('Color','w','Position',[100,100,900,600]);
    tiledlayout(2,1);
    nexttile; plot(result.time(2:end),result.soe.newton_iterations,'b-.');
    ylabel('Newton iterations'); grid on;
    nexttile; plot(result.time(2:end),result.soe.gmres_iterations,'b-.');
    ylabel('GMRES iterations'); xlabel('t'); grid on;
    case_figures(end+1)=fig; figure_names{end+1}=[prefix,'_iterations'];
    for panel=1:2
        fig=figure('Color','w','Units','inches','Position',[1,1,8,8], ...
            'PaperUnits','inches','PaperSize',[8,8],'PaperPosition',[0,0,8,8], ...
            'PaperPositionMode','manual','WindowStyle','normal');
        ax=axes(fig,'Units','normalized','Position',[0.20,0.16,0.75,0.75], ...
            'FontName','Helvetica','FontSize',23,'Box','on','NextPlot','add');
        grid(ax,'on');
        if panel==1
            y=result.defect_l2; y(abs(y)<=100*eps(max(1,max(abs(y)))))=0;
            semilogy(ax,result.time,y,'m-','LineWidth',2); ax.YScale='log';
            xlabel(ax,'$t$','Interpreter','latex');
            ylabel(ax,'$\|U_{\mathrm{Block\mbox{-}BE\mbox{-}SOE}}-U_{\mathrm{BE\mbox{-}FH}}\|_{L^2}$','Interpreter','latex');
            ax.XLim=[0,result.time(end)]; positive=y(y>0);
            if ~isempty(positive)
                lo=10^floor(log10(min(positive))); hi=10^ceil(log10(max(positive)));
                if lo==hi, lo=lo/10; hi=hi*10; end
                ax.YLim=[lo,hi];
            end
            suffix='_defect';
        else
            components=[result.raw.cpu_total,0;result.soe.cpu_total,result.cpu_setup];
            bars=bar(ax,[1,2],components,0.55,'stacked');
            bars(1).FaceColor=[0,0.4470,0.7410]; bars(2).FaceColor=[0.8500,0.3250,0.0980];
            ax.XTick=[1,2]; ax.XTickLabel={'BE-FH','Block-BE-SOE'};
            ax.XTickLabelRotation=0; ax.XAxis.FontSize=20; ax.XLim=[0.4,2.6];
            total=sum(components,2); tmax=max(total); unit=10^(floor(log10(tmax))-1);
            ax.YLim=[0,ceil(1.3*tmax/unit)*unit];
            ylabel(ax,'CPU time (sec)','Interpreter','latex'); suffix='_cpu';
        end
        case_figures(end+1)=fig; figure_names{end+1}=[prefix,suffix];
    end
    for figure_index=1:numel(case_figures)
        fig=case_figures(figure_index); base=fullfile(output_dir,figure_names{figure_index});
        savefig(fig,[base,'.fig']);
        exportgraphics(fig,[base,'.png'],'Resolution',300);
        exportgraphics(fig,[base,'.pdf'],'ContentType','vector');
    end
end

summary=struct2table(summary_rows);
writetable(summary,fullfile(output_dir,'summary.csv'));
writelines(jsonencode(summary_rows,'PrettyPrint',true),fullfile(output_dir,'summary.json'));
assert(isequal(source_files,experiment_source_manifest(project_root)), ...
    'A source file changed during this run.');
disp(summary);
fprintf('Results saved in %s\n',output_dir);
diary off

%% Local functions
function sim=run_fhn_case(sim_para)
beta=sim_para.beta; run_reference=sim_para.run_reference;
h=sim_para.h; tfinal=sim_para.tfinal; F_bd_initial=sim_para.F_bd_initial; run_single=sim_para.run_single;
alpha = sim_para.alpha;
alpha1 = alpha(1); alpha2 = alpha(2); c = alpha(3);
params = sim_para.params;
Du = params.Du; Dv = params.Dv;
epsilon_fhn = params.epsilon; beta_fhn = params.beta;
gamma_fhn = params.gamma; sigma_fhn = params.sigma; a_fhn = params.a;
newton_opts = sim_para.newton_opts;
nx = sim_para.grid(1); ny = sim_para.grid(2);
Lx = sim_para.domain(1); Ly = sim_para.domain(2);
dx = Lx / nx;
dy = Ly / ny;

t0 = sim_para.t0;
N = ceil((tfinal - t0) / h);
t = t0 + (0:N) * h;
[X, Y, K2] = periodic_grid(beta, nx, ny, Lx, Ly);
u0_grid = zeros(nx, ny);
v0_grid = zeros(nx, ny);
u0_grid((X < Lx/2) & (Y < Ly/2)) = sim_para.initial_u;
v0_grid(Y >= Ly/2) = sim_para.initial_v;
% Periodic 3-by-3 Gaussian smoothing.
g = 1/(exp(1/(2*sim_para.smoothing_sigma^2)) + 2);
for dim = 1:2
    u0_grid = (1-2*g)*u0_grid + g*(circshift(u0_grid,1,dim) + circshift(u0_grid,-1,dim));
    v0_grid = (1-2*g)*v0_grid + g*(circshift(v0_grid,1,dim) + circshift(v0_grid,-1,dim));
end
y0 = [u0_grid(:); v0_grid(:)];

%% Weight recovery
[w, weight_info] = CQ_weights_VO_Scarpi_2new(alpha1, alpha2, c, h, N, 'BE');
w = w(:);
reaction_bound = [(1 - a_fhn + a_fhn^2)/3, ...
    (epsilon_fhn*beta_fhn - 1)/2; ...
    (epsilon_fhn*beta_fhn - 1)/2, -epsilon_fhn*gamma_fhn];
one_sided_L = max(eig(reaction_bound));
monotonicity_factor = w(1)*one_sided_L;
if monotonicity_factor >= 1
    warning(['The sufficient uniqueness condition w0*L_N < 1 is violated ', ...
        '(w0*L_N = %.6g). The fully implicit current equation may have ', ...
        'multiple branches or an ill-conditioned Jacobian.'], monotonicity_factor);
end

fprintf('\n============================================================\n');
fprintf('Running BE-CQ FitzHugh--Nagumo system benchmark\n');
fprintf('============================================================\n');
fprintf('Grid          = %d x %d\n', nx, ny);
fprintf('Tfinal / h    = %.4g / %.4g\n', tfinal, h);
fprintf('Time steps    = %d\n', N);
fprintf('D_u / D_v     = %.4e / %.4e\n', Du, Dv);
fprintf('epsilon/beta/gamma/sigma/a = %.4e / %.4e / %.4e / %.4e / %.4e\n', ...
    epsilon_fhn, beta_fhn, gamma_fhn, sigma_fhn, a_fhn);
fprintf('alpha         = [%.3f, %.3f, %.3e]\n', alpha);
fprintf('BE-FH reference = %d\n', run_reference);
fprintf('current solve = reaction-aware FFT-minimal Newton--GMRES\n');
fprintf('w0*L_N        = %.6e\n', monotonicity_factor);

%% SOE settings and numerical solves
comp_opts = sim_para.comp_opts;
comp_opts.l2_scale = sqrt(dx*dy);
budget_opts = sim_para.budget_opts;
F_bd_restart_opts = sim_para.restart_opts;

if run_reference && run_single
    single_opts = sim_para.single_opts;
    single_opts.l2_scale = sqrt(dx*dy);
end
cmpinfo_single = [];
single = [];
cpu_setup_single = NaN;

raw = [];
if run_reference
    raw = be_cq_fhn( ...
        'BE-FH', w, y0, K2, params, dx*dy, h, N, newton_opts);
end

% Verify the RHS bound on the SOE trajectory and restart if needed.
if isempty(F_bd_initial)
    LapU0 = real(ifft2(-K2 .* fft2(u0_grid)));
    LapV0 = real(ifft2(-K2 .* fft2(v0_grid)));
    Ru0 = u0_grid.*(u0_grid - params.a).*(1 - u0_grid) - v0_grid;
    Rv0 = params.epsilon*(params.beta*u0_grid - params.gamma*v0_grid - params.sigma);
    initial_rhs = [params.Du*LapU0(:) + Ru0(:); params.Dv*LapV0(:) + Rv0(:)];
    F_bd_initial = max(sim_para.F_bd_floor, sqrt(dx*dy)*norm(initial_rhs, 2));
    clear LapU0 LapV0 Ru0 Rv0 initial_rhs;
end
validateattributes(F_bd_initial, {'numeric'}, ...
    {'scalar','real','finite','positive'}, mfilename, 'F_bd_initial');
if run_reference
    raw.FU = [];
    raw.PhiHist = [];
    raw.w = [];
end

F_bd = F_bd_initial;
cpu_setup = 0;
cpu_solve_soe = 0;
F_bd_restart_records = struct([]);
for F_bd_attempt = 1:(F_bd_restart_opts.max_restarts + 1)
    comp_opts.maxF_override = F_bd;
    setup_tic = tic;
    cmpinfo = VO_short_long_block_SOE( ...
        w, [], [], 0, NaN, h, comp_opts, budget_opts);
    setup_time_attempt = toc(setup_tic);
    cpu_setup = cpu_setup + setup_time_attempt;

    soe = be_cq_fhn( ...
        'BE-SOE', w, y0, K2, params, dx*dy, h, N, ...
        newton_opts, cmpinfo);
    solve_time_attempt = soe.cpu_total;
    cpu_solve_soe = cpu_solve_soe + solve_time_attempt;
    defect_diagnostics = compute_soe_defect_diagnostics( ...
        w, soe.FU, cmpinfo, weight_info, soe.step_residual, ...
        cmpinfo.tol_hist_abs, false);
    [F_bd_accepted, F_bd_next, restart_record] = ...
        soe_fbd_restart_control(defect_diagnostics, F_bd_attempt, ...
        F_bd_restart_opts);
    restart_record.time_fit = setup_time_attempt;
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
soe.cpu_total_final_attempt = soe.cpu_total;
soe.cpu_total = cpu_solve_soe;
F_bd_restart = struct( ...
    'initial_F_bd', F_bd_initial, ...
    'final_F_bd', defect_diagnostics.F_bd, ...
    'restart_count', numel(F_bd_restart_records) - 1, ...
    'growth_factor', F_bd_restart_opts.growth_factor, ...
    'max_restarts', F_bd_restart_opts.max_restarts, ...
    'attempts', F_bd_restart_records, ...
    'time_fit_total', cpu_setup, ...
    'time_solve_total', cpu_solve_soe);
cmpinfo.F_bd_restart = F_bd_restart;
defect_diagnostics.F_bd_restart = F_bd_restart;

%% Optional single-tail comparison
if run_reference && run_single
    single_opts.maxF_override = defect_diagnostics.F_bd;
    setup_single_tic = tic;
    cmpinfo_single = VO_short_long_SOE( ...
        w, [], [], 0, NaN, h, ...
        single_opts, budget_opts);
    cpu_setup_single = toc(setup_single_tic);
    if isfinite(cmpinfo_single.cost) && ...
            cmpinfo_single.M0 == single_opts.M0_candidates && ...
            ~isempty(cmpinfo_single.fit.a)
        single = be_cq_fhn( ...
            'BE-single-SOE', w, y0, K2, params, dx*dy, h, N, ...
            newton_opts, cmpinfo_single);
    else
        warning('nt_benchmark_FN_System:SingleSOEInfeasible', ...
            ['The fixed-M0 Single-SOE comparison is infeasible for the ', ...
            'prescribed rank and history-error budget. Returning BE-FH ', ...
            'and Block-SOE results without the Single-SOE comparison.']);
    end
end

%% Diagnostics
if run_reference
    defect_l2 = spatial_l2_difference_by_time(soe.U, raw.U, dx, dy);
    if ~isempty(single)
        defect_l2_single = spatial_l2_difference_by_time( ...
            single.U, raw.U, dx, dy);
    else
        defect_l2_single = [];
    end
    cpu_raw = raw.cpu_total;
else
    defect_l2 = [];
    defect_l2_single = [];
    cpu_raw = NaN;
end
m = numel(K2);
Ufinal = reshape(soe.U(1:m,end), size(K2));
Vfinal = reshape(soe.U(m+1:2*m,end), size(K2));
soe.FU = [];
if ~isempty(single)
    single.FU = [];
end

fprintf('\nFitzHugh--Nagumo benchmark summary:\n');
if run_reference
    fprintf('  BE-FH CPU time         = %.6e sec\n', raw.cpu_total);
end
fprintf('  BE-SOE setup time      = %.6e sec\n', cpu_setup);
fprintf('  BE-SOE solve time      = %.6e sec\n', soe.cpu_total);
if ~isempty(single)
    fprintf('  single-SOE setup time  = %.6e sec\n', cpu_setup_single);
    fprintf('  single-SOE solve time  = %.6e sec\n', single.cpu_total);
    fprintf('  single-SOE M0 / R / cost = %d / %d / %d\n', ...
        cmpinfo_single.M0, cmpinfo_single.R, cmpinfo_single.cost);
end
if run_reference
    fprintf('  max L2 compression defect = %.6e\n', max(defect_l2));
    if ~isempty(defect_l2_single)
        fprintf('  max L2 single-SOE defect  = %.6e\n', ...
            max(defect_l2_single));
    end
end
fprintf('  SOE blocks / rank / cost  = %d / %d / %d\n', ...
    cmpinfo.block_count_cmp, cmpinfo.R_total, cmpinfo.cost);
fprintf('  chi_F                     = %.6e\n', ...
    defect_diagnostics.chi_F);
fprintf('  realized history defect   = %.6e\n', ...
    defect_diagnostics.epsilon_hist);
fprintf('  weight recovery diagnostic= %.6e\n', ...
    defect_diagnostics.epsilon_weight);
fprintf('  algebraic defect          = %.6e\n', ...
    defect_diagnostics.epsilon_alg);
fprintf('  F_bd restarts / final F_bd= %d / %.6e\n', ...
    F_bd_restart.restart_count, F_bd_restart.final_F_bd);
fprintf('  final max(u) / max(v)     = %.6e / %.6e\n', ...
    max(Ufinal(:)), max(Vfinal(:)));

sim_para.F_bd_initial = F_bd_initial;
sim = struct();
sim.config = sim_para;
sim.alpha = alpha;
sim.params = params;
sim.newton_options = newton_opts;
sim.monotonicity_factor = monotonicity_factor;
sim.grid = [nx, ny];
sim.domain = [Lx, Ly];
sim.time = t(:);
sim.initial_u = u0_grid;
sim.initial_v = v0_grid;
sim.final_u = Ufinal;
sim.final_v = Vfinal;
sim.h = h;
sim.raw = raw;
sim.soe = soe;
sim.cmpinfo = cmpinfo;
sim.cpu_setup = cpu_setup;
sim.defect_l2 = defect_l2(:);
sim.single = single;
sim.cmpinfo_single = cmpinfo_single;
sim.cpu_setup_single = cpu_setup_single;
sim.defect_l2_single = defect_l2_single(:);
sim.weight_info = weight_info;
sim.defect_diagnostics = defect_diagnostics;
sim.F_bd_restart = F_bd_restart;

end

function vals = spatial_l2_difference_by_time(Ua, Ub, dx, dy)

nt = size(Ua, 2);
vals = zeros(1, nt);
chunk_size = 128;
for first = 1:chunk_size:nt
    last = min(first + chunk_size - 1, nt);
    Udiff = Ua(:,first:last) - Ub(:,first:last);
    vals(first:last) = sqrt(dx*dy*sum(abs(Udiff).^2, 1));
end

end

