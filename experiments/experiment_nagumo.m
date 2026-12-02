%EXPERIMENT_NAGUMO Nagumo experiments.
%% Parameters
sim_para = struct('model','nagumo');
sim_para.alpha = [0.6,0.9,1e-1];
sim_para.betas = [1.6,1.8,2];
sim_para.grid = [256,256];
sim_para.domain = [1,1];
sim_para.t0 = 0;
sim_para.tfinal = 30;
sim_para.h = 2^-8;
sim_para.run_single = false;
sim_para.kappa = 2.5e-4;
sim_para.rho = 15;
sim_para.reaction_a = 0.35;
sim_para.initial_amplitude = 0.5;
sim_para.initial_decay = 100;
sim_para.pattern_F_bd_floor = 1;
sim_para.comparison_F_bd_floor = 0.5;
sim_para.comp_opts = struct('Rmax',30,'Rmin_block',4,'Ms',32,'Bmin',2, ...
    'beta_minus',0.1,'beta_plus',1,'weight_type','hybrid','lambda_reg',1e-14, ...
    'compute_tail_diagnostics',false,'verbose',false);
sim_para.single_opts = struct('Rmin',1,'Rmax',20,'bmin',1e-4,'bmax',2, ...
    'weight_type','hybrid','lambda_reg',1e-14,'M0_candidates',32, ...
    'compute_tail_diagnostics',false,'verbose',false);
sim_para.budget_opts = struct('mode','hp','p',1,'Chp',1e-3);
sim_para.newton_opts = struct('rtol',1e-10,'atol',1e-12,'max_newton',30, ...
    'eta_max',0.1,'eta_min',1e-6,'eta_gamma',0.9, ...
    'linear_tol_factor',0.1,'gmres_restart',30,'gmres_max_iterations',300, ...
    'armijo_c1',1e-4,'backtrack_factor',0.5,'max_backtrack',40);
sim_para.restart_opts = struct('growth_factor',2,'max_restarts',3,'verbose',true);
output_name = 'nagumo';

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

%% Patterns and comparisons
summary_rows=struct([]);
for group_index=1:2
    if group_index==1
        group='patterns'; result_suffix='_results';
        sim_para.F_bd_floor=sim_para.pattern_F_bd_floor;
        betas=sim_para.betas([end,1:end-1]);
    else
        group='comparison'; result_suffix='_comparison';
        sim_para.F_bd_floor=sim_para.comparison_F_bd_floor;
        betas=sim_para.betas;
    end
    case_dir=fullfile(output_dir,group); mkdir(case_dir);
    for beta=betas
        sim_para.beta=beta;
        sim_para.run_reference=(group_index==2 || beta==2);
        prefix=sprintf('ac_beta%02d',round(10*beta));
        sim=run_nagumo_case(sim_para);
        assert(sim.defect_diagnostics.dual_certified);
        result=compact_pde_result(sim,sim_para.model,beta);
        metadata.configuration=sim.config; metadata.finished_at=char(datetime('now'));
        metadata.timing_definition='One run; Block fitting and restarted solves included; shared CQ recovery and certificates excluded.';
        save(fullfile(case_dir,[prefix,result_suffix,'.mat']),'result','metadata','-v7');
        writelines(jsonencode(result.defect_diagnostics,'PrettyPrint',true),fullfile(case_dir,[prefix,'_diagnostics.json']));
        row=struct('group',group,'beta',beta,'N',numel(result.time)-1, ...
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
        if group_index==1
            nx=result.grid(1); ny=result.grid(2);
            [X,Y]=ndgrid((0:nx-1)*result.domain(1)/nx,(0:ny-1)*result.domain(2)/ny);
            fig=figure('Color','w','Position',[100,100,650,550]);
            surf(X,Y,result.final_u,'EdgeColor','none'); view(2); axis equal tight; colorbar;
            xlabel('$x$','Interpreter','latex'); ylabel('$y$','Interpreter','latex');
            title(sprintf('$u(x,y,T)$, $\\beta=%.1f$',beta),'Interpreter','latex');
            case_figures(end+1)=fig; figure_names{end+1}=[prefix,'_solution'];
            fig=figure('Color','w','Position',[100,100,900,600]);
            tiledlayout(2,1);
            nexttile; plot(result.time(2:end),result.soe.newton_iterations,'b-.');
            ylabel('Newton iterations'); grid on;
            nexttile; plot(result.time(2:end),result.soe.gmres_iterations,'b-.');
            ylabel('GMRES iterations'); xlabel('t'); grid on;
            case_figures(end+1)=fig; figure_names{end+1}=[prefix,'_iterations'];
        end
        if group_index==2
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
        end
        for figure_index=1:numel(case_figures)
            fig=case_figures(figure_index); base=fullfile(case_dir,figure_names{figure_index});
            savefig(fig,[base,'.fig']);
            exportgraphics(fig,[base,'.png'],'Resolution',300);
            exportgraphics(fig,[base,'.pdf'],'ContentType','vector');
        end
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
function sim=run_nagumo_case(sim_para)
beta=sim_para.beta; run_reference=sim_para.run_reference;
alpha = sim_para.alpha;
alpha1 = alpha(1); alpha2 = alpha(2); c = alpha(3);
kappa = sim_para.kappa;
rho = sim_para.rho;
reaction_a = sim_para.reaction_a;
reaction_name = 'standard-allen-cahn';
newton_opts = sim_para.newton_opts;
nx = sim_para.grid(1); ny = sim_para.grid(2);
Lx = sim_para.domain(1); Ly = sim_para.domain(2);
dx = Lx / nx;
dy = Ly / ny;

t0 = sim_para.t0;
tfinal = sim_para.tfinal;
h = sim_para.h;
N = ceil((tfinal - t0) / h);
t = t0 + (0:N) * h;
[X, Y, K2] = periodic_grid(beta, nx, ny, Lx, Ly);
u0_grid = sim_para.initial_amplitude*exp(-sim_para.initial_decay*((X-Lx/2).^2 + (Y-Ly/2).^2));
u0 = u0_grid(:);

%% Weight recovery and full-history reference
[w, weight_info] = CQ_weights_VO_Scarpi_2new(alpha1, alpha2, c, h, N, 'BE');
w = w(:);
one_sided_L = rho*(1 - reaction_a + reaction_a^2)/3;
monotonicity_factor = w(1)*one_sided_L;
if monotonicity_factor >= 1
    warning(['The sufficient uniqueness condition w0*L_N < 1 is violated ', ...
        '(w0*L_N = %.6g). The fully implicit current equation may have ', ...
        'multiple branches or an ill-conditioned Jacobian.'], monotonicity_factor);
end

fprintf('\n============================================================\n');
fprintf('Running BE-CQ Allen--Cahn PDE benchmark\n');
fprintf('============================================================\n');
fprintf('Grid          = %d x %d\n', nx, ny);
fprintf('Tfinal / h    = %.4g / %.4g\n', tfinal, h);
fprintf('Time steps    = %d\n', N);
fprintf('kappa / rho   = %.4e / %.4e\n', kappa, rho);
fprintf('reaction      = %s\n', reaction_name);
fprintf('reaction a    = %.6g\n', reaction_a);
fprintf('alpha         = [%.3f, %.3f, %.3e]\n', alpha);
fprintf('BE-FH reference = %d\n', run_reference);
fprintf('current solve = reaction-shifted FFT-minimal Newton--GMRES\n');
fprintf('w0*L_N        = %.6e\n', monotonicity_factor);

raw = [];
if run_reference
    raw = be_cq_nagumo('BE-FH', w, u0, K2, kappa, rho, reaction_a, ...
        dx*dy, h, N, newton_opts);
end

%% SOE planning and compressed-history solve
comp_opts = sim_para.comp_opts;
comp_opts.l2_scale = sqrt(dx*dy);
budget_opts = sim_para.budget_opts;
F_bd_restart_opts = sim_para.restart_opts;

run_single_tail_comparison = sim_para.run_single;
single_opts = sim_para.single_opts;
single_opts.l2_scale = sqrt(dx*dy);
cmpinfo_single = [];
single = [];
cpu_setup_single = NaN;

% Verify the RHS bound on the SOE trajectory and restart if needed.
initial_rhs = kappa*real(ifft2(-K2 .* fft2(u0_grid))) ...
    + rho*(u0_grid.*(1 - u0_grid).*(u0_grid - reaction_a));
F_bd_initial = max(sim_para.F_bd_floor, sqrt(dx*dy)*norm(initial_rhs(:), 2));
clear initial_rhs;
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

    soe = be_cq_nagumo( ...
        'BE-SOE', w, u0, K2, kappa, rho, reaction_a, ...
        dx*dy, h, N, newton_opts, cmpinfo);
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
if run_single_tail_comparison && run_reference
    single_opts.maxF_override = defect_diagnostics.F_bd;
    setup_single_tic = tic;
    cmpinfo_single = VO_short_long_SOE( ...
        w, [], [], 0, NaN, h, ...
        single_opts, budget_opts);
    cpu_setup_single = toc(setup_single_tic);
    validate_single_tail_fit(cmpinfo_single, single_opts.M0_candidates);
    single = be_cq_nagumo( ...
        'BE-single-SOE', w, u0, K2, kappa, rho, reaction_a, ...
        dx*dy, h, N, newton_opts, cmpinfo_single);
end

%% Diagnostics
if run_reference
    defect_l2 = spatial_l2_by_time(soe.U - raw.U, dx, dy);
    if ~isempty(single)
        defect_l2_single = spatial_l2_by_time(single.U - raw.U, dx, dy);
    else
        defect_l2_single = [];
    end
    cpu_raw = raw.cpu_total;
else
    defect_l2 = [];
    defect_l2_single = [];
    cpu_raw = NaN;
end
soe.FU = [];
if ~isempty(single)
    single.FU = [];
end

fprintf('\nPDE benchmark summary:\n');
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
fprintf('max solution at final time = %.6e\n', max(soe.U(:,end)));

sim = struct();
sim.config = sim_para;
sim.alpha = alpha;
sim.kappa = kappa;
sim.rho = rho;
sim.reaction_a = reaction_a;
sim.reaction_name = reaction_name;
sim.newton_options = newton_opts;
sim.monotonicity_factor = monotonicity_factor;
sim.grid = [nx, ny];
sim.domain = [Lx, Ly];
sim.time = t(:);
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

function validate_single_tail_fit(cmpinfo_single, M0_fixed)

if ~isfinite(cmpinfo_single.cost) || cmpinfo_single.M0 ~= M0_fixed || ...
        isempty(cmpinfo_single.fit.a)
    error(['The fixed-M0 single-tail SOE fit is infeasible. ', ...
        'Increase single_opts.Rmax or adjust the global node interval.']);
end

end

function vals = spatial_l2_by_time(Udiff, dx, dy)

vals = sqrt(dx*dy*sum(abs(Udiff).^2, 1));

end

