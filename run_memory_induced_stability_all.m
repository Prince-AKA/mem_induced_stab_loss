%% run_memory_induced_stability_all.m

%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%  Amir K. Afshar                                                                        %%
%%  29 November 2026                                                                      %%
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%                                                                                         %%
%  Unified reproducibility script for "Memory-Induced Stability Loss and Covariance       %% 
%  Singularities in Reduced-Order Stochastic Output Feedback Systems" (Part I) manuscript %%
%                                                                                         %%
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%  This bad boy runs the structural Schur complement verification, zero-frequency         %%
%  obstruction, critical-mode/noise/visibility audit, covariance asymptotic,              %%
%  1,000-case parameter family study, fixed-controller Monte Carlo study,                 %%
%  memory sweep, and representative trajectory diagnostics all in one shot.               %%
%  *Requires MATLAB Control System Toolbox* (uses icare, lyap, exportgraphics)            %%
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

clear; clc; close all;

opts.omega = 1; opts.gm=0.002; opts.nth=5; opts.g=0.45; opts.Delta = 1;
opts.Q=diag([15 15 .5 .5]); opts.R=1;
opts.eta_scan=logspace(log10(.02),log10(30),180);
opts.k=2:6; opts.det_tol=1e-9; opts.root_tol=2e-8;
opts.asym_tol=0.08; % applied to last reliable two near-critical points
opts.case_g=[.35 .45 .55]; opts.case_Delta = [.8 1 1.2];
opts.case_gm=[.001 .002 .004]; opts.case_Qscale=[.75 1 1.25];
opts.case_Rscale=[.75 1 1.25];
opts.output='optomech_unified_results.mat';
% The only user-facing run switch:
%   false = smoke/pilot run; true = full manuscript run.
run_full_study = true;

% Dependent settings are assigned automatically below.
if run_full_study
    study.N_cases=1000;
    study.scan_points=180;
    mc.N_mc=100000;
else
    study.N_cases=50;
    study.scan_points=60;
    mc.N_mc=100;
end
study.seed=20261128;
study.eta_min=0.02; study.eta_max=30;
study.det_points=10;
study.k=2:6;
study.struct_tol=1e-9;
study.root_tol=1e-8;
study.lyap_tol=1e-8;
study.asym_target=0.01;
study.output_prefix='optomech_robustness';
% All six varied parameters; fixed optical Q entries and thermal occupation.
study.bounds=[0.20 0.70; 0.60 1.40; 0.0005 0.008; ...
              5 30; 5 30; 0.25 4];
study.log_columns=[3 4 5 6];

% Additional reproducibility settings.
mc.eta_target=2.0;
mc.seeds=20261127:20261206;
mc.perturbation=[0.8,1.2];
mc.output_prefix='optomech_unified_mc';
sweep.eta_grid=logspace(log10(.05),log10(5),30);
sweep.N_trials=25;
sweep.seed=20261128;
sweep.output_prefix='optomech_unified_sweep';
trajectory.eta = 2.0;
trajectory.dt=2e-3;
trajectory.T=25;
trajectory.output_prefix='optomech_unified_trajectory';


%% STAGE 1: exact 4x4 Schur complement, rank-one factor, scalar polynomial
fprintf('\nSTAGE 1: structured characteristic verification\n');
[eta_c,base]=find_crossing(opts);
assert(isfinite(eta_c),'No positive-frequency stability crossing was bracketed.');
eta_tests=unique([.12 .45 eta_c .95 2]);
all_err=[]; all_matrix_err=[];
for eta = eta_tests
  m = build_model(eta,opts);
  d=verify_structured_characteristic(m.Acl,m.Amm,m.Amc,m.Acm,m.Acc,m.Bm,m.L,m.K,m.Cm,m.Cc,m.Ar,m.Br,m.Cr);
  all_err=[all_err; d.relative_det_error(:)];
  all_matrix_err=[all_matrix_err; d.relative_matrix_error(:)];
end
fprintf('Max determinant residual: %.3e; max 4x4 matrix residual: %.3e\n',max(all_err),max(all_matrix_err));
assert(max(all_matrix_err)<opts.det_tol,'Schur matrix/rank-one sign or block error.');
assert(max(all_err)<opts.det_tol,'Structured polynomial disagrees with 6x6 determinant.');
m = build_model(eta_c,opts);
[lam,~,~]=critical_mode(m.Acl);

% Solve real/imag polynomial equations in (eta,frequency) by fminsearch,
% then independently compare to direct spectral root.
objective=@(z) boundary_objective(z,opts);
z=fminsearch(objective,[eta_c abs(imag(lam))], ...
    optimset('Display','off','TolX',1e-12,'TolFun',1e-24,'MaxFunEvals',4000));
root_res = sqrt(boundary_objective(z,opts));
assert(root_res<1e-7 && abs(z(1)-eta_c)<opts.root_tol, ...
    'Imaginary-axis polynomial root does not match spectral root.');
fprintf('eta_critical=%.12f; omega_critical=%.12f; polynomial residual %.3e\n',eta_c,z(2),root_res);
stage1 = struct('eta_critical',eta_c,'omega_critical',z(2), ...
    'max_det_error',max(all_err),'max_matrix_error',max(all_matrix_err), ...
    'root_residual',root_res,'eta_structured',z(1));

%% STAGE 1B: Zero-Frequency Obstruction and Static Model Factorization
% At s = 0 the environmental resolvent is exactly the static Schur complement.
% If the environmental block and both reduced separation principle factors
% are Hurwitz, the full augmented loop cannot have a zero eigenvalue.
fprintf('\nSTAGE 1B: zero-frequency obstruction\n');
zero_frequency=zero_frequency_audit(eta_c,opts);
fprintf('det(-A_full)=%.3e, det(-A_env)=%.3e, zero-frequency residual=%.3e\n', ...
    zero_frequency.full_determinant,zero_frequency.environment_determinant, ...
    zero_frequency.factorization_residual);
assert(zero_frequency.factorization_residual<1e-8, ...
    'Zero-frequency separation factorization failed.');
assert(zero_frequency.static_A_residual<1e-10 && zero_frequency.static_C_residual<1e-10, ...
    'Reduced model is not the exact zero-frequency Schur complement.');
assert(zero_frequency.full_determinant_abs>1e-10, ...
    'Full loop is too close to a zero-frequency singularity.');

%% STAGE 2: Simple Critical pair, Sensitivity, Diffusion Excitation, Projection
fprintf('\nSTAGE 2: critical eigenmode\n');
mode=critical_diagnostics(eta_c,opts);
assert(mode.gap>1e-6 && mode.beta>0 && mode.q>0 && mode.Hv_norm>0,'Critical-mode assumptions fail: inspect diagnostics.');
assert(mode.derivative_rel_error<5e-4,'Eigenvalue derivative check failed.');
fprintf('lambda = %+.10g%+.10gi, beta = %.9g, gap=%.6g, q=%.6g, ||Hv||=%.6g\n',real(mode.lambda),imag(mode.lambda),mode.beta,mode.gap,mode.q,mode.Hv_norm);

%% STAGE 3: Matrix-Valued Asymptotic and Actual Riccati Discrepancy
fprintf('\nSTAGE 3: near-critical covariance asymptotic\n');
k=opts.k(:); 
distance=10.^(-k); 
n=numel(k);
actual=nan(n,1); 
mismatch = actual; 
err = actual; 
lyap_res = actual;
scaled_matrices=zeros(2,2,n); 
P_r_norm = actual;

for i=1:n

  eta = eta_c-distance(i); 
  m = build_model(eta,opts);
  assert(max(real(eig(m.Acl)))<0,'Near-critical point not stable.');
  X=lyap(m.Acl,m.Dcl); X=(X+X')/2;
  Pa = m.H*X*m.H'; Pr=m.Vr;
  scaled_matrices(:,:,i)=distance(i)*Pa;
  actual(i)=norm(Pa,'fro'); mismatch(i)=norm(Pa-Pr,'fro');
  P_r_norm(i)=norm(Pr,'fro');
  err(i)=norm(scaled_matrices(:,:,i)-mode.coefficient,'fro')/norm(mode.coefficient,'fro');
  lyap_res(i)=norm(m.Acl*X+X*m.Acl'+m.Dcl,'fro')/max(1,norm(m.Dcl,'fro'));

end

stage3 = table(k,distance,actual,mismatch,P_r_norm,err,lyap_res, ...
  'VariableNames',{'k','distance','actual_MSE_cov_norm','covariance_mismatch_norm', ...
  'reduced_Riccati_norm','relative_matrix_asymptotic_error','relative_lyap_residual'});
disp(stage3);
assert(all(lyap_res<1e-6),'Stationary Lyapunov residual too large.');
% Not every parameterization will meet the chosen asymptotic accuracy at 1e-6.
if ~(err(end)<opts.asym_tol && err(end)<err(1))
 warning('Asymptotic convergence tolerance not met: inspect conditioning and gap.');
end

%% STAGE 4: reproducible broad parameter robustness and hypothesis audit
fprintf('\nSTAGE 4: %d Latin-hypercube parameter configurations\n',study.N_cases);
rng(study.seed,'twister');
U=latin_hypercube_local(study.N_cases,6);
values=zeros(study.N_cases,6);
for j=1:6
    lo = study.bounds(j,1); hi = study.bounds(j,2);
    if ismember(j,study.log_columns)
        values(:,j)=exp(log(lo)+U(:,j)*(log(hi)-log(lo)));
    else
        values(:,j)=lo+U(:,j)*(hi-lo);
    end
end
% One row per case and one row per crossing, including rejected crossings.
case_id=(1:study.N_cases)';
status=repmat({''},study.N_cases,1);
message=repmat({''},study.N_cases,1);
n_cross=zeros(study.N_cases,1);
n_qual=zeros(study.N_cases,1);
max_matrix_error=nan(study.N_cases,1);
max_det_error=nan(study.N_cases,1);
first_eta = nan(study.N_cases,1);
case_rows = table(case_id,values(:,1),values(:,2),values(:,3),values(:,4),values(:,5),values(:,6),status,message,n_cross,n_qual,first_eta, ...
    max_matrix_error,max_det_error,'VariableNames',{'case_id','g','Delta','gamma_m','Q11','Q22','R', ...
    'status','message','n_crossings','n_qualified','first_eta','max_matrix_error','max_det_error'});
crossing_rows = table(); convergence_rows = table();

for ci=1:study.N_cases
    o=opts;
    o.g=values(ci,1); o.Delta = values(ci,2); o.gm=values(ci,3);
    o.Q(1,1)=values(ci,4); o.Q(2,2)=values(ci,5); o.R=values(ci,6);

    try
        % Test exact matrix reduction at several eta and complex s values.
        errsM=[]; 
        errsD=[];

        for eta_test=[study.eta_min sqrt(study.eta_min*study.eta_max) study.eta_max]
            mt = build_model(eta_test,o);
            dd = verify_structured_characteristic(mt.Acl,mt.Amm,mt.Amc,mt.Acm,mt.Acc,mt.Bm,mt.L,mt.K,mt.Cm,mt.Cc,mt.Ar,mt.Br,mt.Cr,study.det_points,ci);
            errsM = [errsM;dd.relative_matrix_error(:)]; 
            errsD = [errsD;dd.relative_det_error(:)];
        end

        case_rows.max_matrix_error(ci) = max(errsM);
        case_rows.max_det_error(ci) = max(errsD);

        if max(errsM)>study.struct_tol || max(errsD)>study.struct_tol
            case_rows.status{ci}='STRUCTURAL_FAIL';
            case_rows.message{ci}='Schur/rank-one or determinant residual exceeds tolerance';
            continue;
        end

        [crossings,scan_status] = all_crossings(o,study);
        case_rows.n_crossings(ci) = numel(crossings);
        if isempty(crossings)
            case_rows.status{ci} = scan_status;
            continue;
        end
        
        case_rows.first_eta(ci) = crossings(1).eta;
        qualified = 0;

        for cj=1:numel(crossings)

            cr = crossings(cj);
            [row,cv] = audit_crossing(ci,cj,cr,o,study);
            crossing_rows = [crossing_rows;row];
            convergence_rows = [convergence_rows;cv];

            if strcmp(row.status{1},'QUALIFIED')
                qualified = qualified+1;
            end
        end

        case_rows.n_qualified(ci) = qualified;

        if qualified==numel(crossings)
            case_rows.status{ci}='ALL_QUALIFIED';
        elseif qualified>0
            case_rows.status{ci}='PARTIAL_QUALIFIED';
        else
            case_rows.status{ci}='NO_QUALIFYING_CROSSING';
        end

    catch ME
        case_rows.status{ci}='SOLVER_OR_NUMERIC_FAILURE';
        case_rows.message{ci}=ME.message;
    end

    if mod(ci,10) == 0 || ci == study.N_cases

        fprintf('  Completed %d/%d cases\n',ci,study.N_cases);
        writetable(case_rows, [study.output_prefix '_cases.csv']);

        if ~isempty(crossing_rows)

            writetable(crossing_rows,[study.output_prefix '_crossings.csv']);

        end

        if ~isempty(convergence_rows)

            writetable(convergence_rows,[study.output_prefix '_convergence.csv']);

        end

        save([study.output_prefix '_checkpoint.mat'],'study','case_rows','crossing_rows','convergence_rows');
    end
end

writetable(case_rows,[study.output_prefix '_cases.csv']);

if ~isempty(crossing_rows)
    writetable(crossing_rows,[study.output_prefix '_crossings.csv'])
end

if ~isempty(convergence_rows)
    writetable(convergence_rows, [study.output_prefix '_convergence.csv'])
end

save([study.output_prefix '_results.mat'],'study','case_rows','crossing_rows','convergence_rows','stage1','mode','stage3','scaled_matrices');
figure('Color','w');
valid=isfinite(case_rows.first_eta);
histogram(case_rows.first_eta(valid),30);
xlabel('First critical memory ratio');ylabel('Configurations');
title('Parameter Family Stability Thresholds');grid on;
exportgraphics(gcf,[study.output_prefix '_threshold_histogram.png'],'Resolution',250);

if ~isempty(convergence_rows)
    figure('Color','w');hold on;
    good=isfinite(convergence_rows.relative_matrix_error) & convergence_rows.relative_matrix_error>0;
    scatter(convergence_rows.distance(good),convergence_rows.relative_matrix_error(good),12,'filled');
    set(gca,'XScale','log','YScale','log');grid on;
    xlabel('Distance to Critical Ratio');ylabel('Relative Matrix Asymptotic Error');
    title('Near-Critical Asymptotic Convergence Across Parameter Family');
    exportgraphics(gcf,[study.output_prefix '_convergence.png'],'Resolution',250);
end
fprintf('Study complete. Qualified cases: %d/%d. Results prefix: %s\n', ...
    sum(case_rows.n_qualified>0),study.N_cases,study.output_prefix);

%% STAGE 5: Fixed-Controller Uncertainty Monte Carlo, Memory Sweep, Trajectories
% This section uses the same plant/noise and Riccati conventions as Stages 1--4.
% The fixed-controller experiment is intentionally reported with stability
% probability first; conditional costs and phonon proxies exclude unstable
% trials and are never interpreted as unconditional expectations.
mc_results = struct();
if run_full_study
    fprintf('\nSTAGE 5A: fixed-controller Monte Carlo (%d trials x %d seeds)\n', mc.N_mc,numel(mc.seeds));
    mc_results = run_fixed_controller_mc(opts,mc);
    save([mc.output_prefix '_results.mat'],'mc_results','-v7.3');
end

fprintf('\nSTAGE 5B: memory sweep with uncertainty bands\n');
sweep_results=run_memory_sweep(opts,sweep);
save([sweep.output_prefix '_results.mat'],'sweep_results','-v7.3');

fprintf('\nSTAGE 5C: representative trajectory and error diagnostics\n');
trajectory_results=run_trajectory_diagnostic(opts,trajectory);
save([trajectory.output_prefix '_results.mat'],'trajectory_results','-v7.3');

save(opts.output,'opts','study','stage1','zero_frequency','mode','stage3', ...
    'case_rows','crossing_rows','convergence_rows','mc_results', ...
    'sweep_results','trajectory_results','-v7.3');
fprintf('\nUnified Part I simulation complete.\n');

%% Generate Fig 1 (optomech_mechanism_stability.png)
eta_grid = opts.eta_scan;
absc_full = zeros(size(eta_grid));
absc_stat = zeros(size(eta_grid));
for idx = 1:numel(eta_grid)
    m_tmp = build_model(eta_grid(idx), opts);
    % Full-order reference closed loop (plant + full Kalman/LQG)
    [Kf, Lf] = full_controller(eta_grid(idx), opts);
    Af_cl = [m_tmp.Amm, m_tmp.Amc, -m_tmp.Bm*Lf; ...
        m_tmp.Acm, m_tmp.Acc, zeros(2,4); ...
        Kf*m_tmp.Cm, Kf*m_tmp.Cc, [m_tmp.Amm m_tmp.Amc; m_tmp.Acm m_tmp.Acc] - [m_tmp.Bm; zeros(2,1)]*Lf - Kf*[m_tmp.Cm m_tmp.Cc]];
    absc_full(idx) = max(real(eig(Af_cl)));
    absc_stat(idx) = max(real(eig(m_tmp.Acl)));
end

figure('Color','w');
semilogx(eta_grid, absc_full, 'r-', 'LineWidth', 1.6); hold on;
semilogx(eta_grid, absc_stat, 'b--', 'LineWidth', 1.6);
yline(0, 'k:', 'LineWidth', 1);
xline(eta_c, 'k-.', sprintf('\\eta_c \\approx %.6f', eta_c), 'LineWidth', 1.2);
xlabel('Bath-memory ratio \eta = \omega_m / \gamma_M');
ylabel('Closed-loop spectral abscissa \alpha(\eta)');
legend('Full-order reference', 'Static reduced observer', 'Location', 'northwest');
grid on;
exportgraphics(gcf, 'optomech_mechanism_stability.png', 'Resolution', 300);

%% Generate Fig 2: (optomech_eigenvalue_sensitivity.png)
eps_fd = 1e-7;
m0 = build_model(eta_c, opts);
mp = build_model(eta_c + eps_fd, opts);
mm = build_model(eta_c - eps_fd, opts);
[lam_c, v_c, w_c] = critical_mode(m0.Acl);
denom = w_c' * v_c;

dA_plant = zeros(6); dA_plant(1:4,1:4) = (mp.Acl(1:4,1:4) - mm.Acl(1:4,1:4))/(2*eps_fd);
dA_red   = zeros(6); dA_red(5:6,5:6)   = (mp.Ar - mm.Ar)/(2*eps_fd);
dA_obs   = zeros(6); dA_obs(5:6,:)     = (mp.Acl(5:6,:) - mm.Acl(5:6,:))/(2*eps_fd) - dA_red(5:6,:);
dA_ctrl  = zeros(6); dA_ctrl(1:2,5:6)  = (-mp.Bm*mp.L + mm.Bm*mm.L)/(2*eps_fd);

contrib = real([w_c'*dA_plant*v_c, w_c'*dA_red*v_c, w_c'*dA_obs*v_c, w_c'*dA_ctrl*v_c] / denom);
figure('Color','w');
bar(categorical({'Plant','Reduced model','Observer gain','Control gain'}), contrib);
ylabel('Contribution to \Re(d\lambda/d\eta) at \eta_c');
grid on;
exportgraphics(gcf, 'optomech_eigenvalue_sensitivity.png', 'Resolution', 300);


%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%                       Pretty Local Function Interface                        %%
%% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function z=zero_frequency_audit(eta,o)

m = build_model(eta,o);
Ac=m.Ar-m.Br*m.L;
Ae=m.Ar-m.K*m.Cr;
full_det=det(-m.Acl);
env_det=det(-m.Acc);
factored=env_det*det(-Ac)*det(-Ae);
z = struct('full_determinant',full_det,'full_determinant_abs',abs(full_det), ...
    'environment_determinant',env_det,'controller_eigenvalues',eig(Ac), ...
    'estimator_eigenvalues',eig(Ae),'factored_determinant',factored, ...
    'factorization_residual',abs(full_det-factored)/max(1,abs(full_det)), ...
    'max_environment_abscissa',max(real(eig(m.Acc))), ...
    'max_controller_abscissa',max(real(eig(Ac))), ...
    'max_estimator_abscissa',max(real(eig(Ae))), ...
    'static_A_residual',norm(m.Ar-(m.Amm-m.Amc*(m.Acc\m.Acm)),'fro'), ...
    'static_C_residual',norm(m.Cr-(m.Cm-m.Cc*(m.Acc\m.Acm)),'fro'));
end


function out = run_fixed_controller_mc(o,mc)

nom = build_model(mc.eta_target,o);
[Kfull,Lfull] = full_controller(mc.eta_target,o);
Kstat = nom.K; 
Lstat = nom.L; 
rstat = struct('Ar',nom.Ar,'Br',nom.Br,'Cr',nom.Cr);
n = numel(mc.seeds); 
N = mc.N_mc;
out = struct(); 
out.seeds = mc.seeds; 
out.N_mc = N; 
out.eta_target = mc.eta_target;
out.seed_results = struct();
stab_full = zeros(n,1); 
stab_stat = zeros(n,1);
nfmed = zeros(n,1); 
nsmed = zeros(n,1); 
Jfmed = zeros(n,1); 
Jsmed = zeros(n,1);
nfI = zeros(n,1); 
nsI = zeros(n,1); 
last = struct();

    for si=1:n
        rng(mc.seeds(si),'twister');
        nf=nan(N,1); ns=nf; Jf=nf; Js=nf;

        for k=1:N
            q = mc.perturbation(1)+diff(mc.perturbation)*rand(5,1);
            p = plant_from_values(o.omega,o.gm*q(4),o.nth*q(5),o.g*q(1),o.omega/mc.eta_target*q(2),o.Delta*q(3));
            [nf(k),Jf(k)] = fixed_eval(p,Kfull,Lfull,o.Q,o.R,true);
            [ns(k),Js(k)] = fixed_eval(p,Kstat,Lstat,o.Q,o.R,false,rstat);
        end

        stab_full(si)=100*mean(isfinite(nf)); stab_stat(si)=100*mean(isfinite(ns));
        nfmed(si)=median(nf,'omitnan'); nsmed(si)=median(ns,'omitnan');
        Jfmed(si)=median(Jf,'omitnan'); Jsmed(si)=median(Js,'omitnan');
        nfI(si)=iqr(nf); nsI(si)=iqr(ns);
        key = sprintf('seed_%d',mc.seeds(si));
        out.seed_results.(key) = struct('stability_full_pct',stab_full(si), ...
            'stability_static_pct',stab_stat(si),'full_phonon_median',nfmed(si), ...
            'static_phonon_median',nsmed(si),'full_cost_median',Jfmed(si), ...
            'static_cost_median',Jsmed(si),'full_phonon_iqr',nfI(si),'static_phonon_iqr',nsI(si));
        if si==n, last = struct('full_phonon',nf,'static_phonon',ns,'full_cost',Jf,'static_cost',Js); end
        fprintf(' seed %d: full %.3f%%, static %.3f%% stable\n',mc.seeds(si),stab_full(si),stab_stat(si));
    end

    out.stability_full_range=[min(stab_full),max(stab_full)];
    out.stability_static_range=[min(stab_stat),max(stab_stat)];
    out.full_phonon_median_range=[min(nfmed),max(nfmed)];
    out.static_phonon_median_range=[min(nsmed),max(nsmed)];
    out.full_cost_median_range=[min(Jfmed),max(Jfmed)];
    out.static_cost_median_range=[min(Jsmed),max(Jsmed)];
    out.full_phonon_iqr_range=[min(nfI),max(nfI)];
    out.static_phonon_iqr_range=[min(nsI),max(nsI)];
    out.last_seed=last;

end

function out=run_memory_sweep(o,s)

N=numel(s.eta_grid); out = struct();
out.eta = s.eta_grid(:); out.full_nom=nan(N,1); out.static_nom=nan(N,1);
out.full_p25=nan(N,1); out.full_p75=nan(N,1);
out.static_p25=nan(N,1); out.static_p75=nan(N,1);
out.full_stability=nan(N,1); out.static_stability=nan(N,1);
rng(s.seed,'twister');

for i=1:N
    eta = s.eta_grid(i); m = build_model(eta,o); 
    [Kf,Lf]=full_controller(eta,o);
    p=plant_from_values(o.omega,o.gm,o.nth,o.g,o.omega/eta,o.Delta);
    [out.full_nom(i),~]=fixed_eval(p,Kf,Lf,o.Q,o.R,true);
    rstat = struct('Ar',m.Ar,'Br',m.Br,'Cr',m.Cr);
    [out.static_nom(i),~]=fixed_eval(p,m.K,m.L,o.Q,o.R,false,rstat);
    vf=nan(s.N_trials,1); vs=vf; sf=false(s.N_trials,1); ss = sf;
    for k=1:s.N_trials
        q=.8+.4*rand(5,1);
        pp=plant_from_values(o.omega,o.gm*q(4),o.nth*q(5),o.g*q(1), ...
            o.omega/eta*q(2),o.Delta*q(3));
        [vf(k),~]=fixed_eval(pp,Kf,Lf,o.Q,o.R,true);
        [vs(k),~]=fixed_eval(pp,m.K,m.L,o.Q,o.R,false,rstat);
        sf(k)=isfinite(vf(k)); ss(k)=isfinite(vs(k));
    end
    out.full_p25(i)=prctile(vf,25); out.full_p75(i)=prctile(vf,75);
    vf_ok=vf(isfinite(vf)); vs_ok=vs(isfinite(vs));
    if ~isempty(vf_ok), out.full_p25(i)=prctile(vf_ok,25); out.full_p75(i)=prctile(vf_ok,75); end
    if ~isempty(vs_ok), out.static_p25(i)=prctile(vs_ok,25); out.static_p75(i)=prctile(vs_ok,75); end
    out.full_stability(i)=100*mean(sf); out.static_stability(i)=100*mean(ss);
end
T = table(out.eta,out.full_nom,out.static_nom,out.full_p25,out.full_p75, ...
    out.static_p25,out.static_p75,out.full_stability,out.static_stability, ...
    'VariableNames',{'eta','full_nominal','static_nominal','full_p25','full_p75', ...
    'static_p25','static_p75','full_stability_pct','static_stability_pct'});
writetable(T,[s.output_prefix '.csv']);
f=figure('Color','w'); tiledlayout(2,1);
nexttile; hold on;
fill([out.eta;flipud(out.eta)],[out.static_p25;flipud(out.static_p75)], ...
    [.75 .85 1],'EdgeColor','none','FaceAlpha',.5);
fill([out.eta;flipud(out.eta)],[out.full_p25;flipud(out.full_p75)], ...
    [1 .8 .8],'EdgeColor','none','FaceAlpha',.6);
loglog(out.eta,out.static_nom,'b--s',out.eta,out.full_nom,'r-o','LineWidth',1.4);
grid on; xlabel('Memory ratio \eta_M'); ylabel('Phonon proxy');
legend('Static IQR','Full IQR','Static nominal','Full nominal','Location','best');
nexttile; semilogx(out.eta,out.static_stability,'b--',out.eta,out.full_stability,'r-', ...
    'LineWidth',1.4); grid on; xlabel('Memory ratio \eta_M');
yl=ylabel('Stable trials (%)');
legend('Static','Full','Location','best');
exportgraphics(f,[s.output_prefix '.png'],'Resolution',300);
end

function out=run_trajectory_diagnostic(o,t)
m = build_model(t.eta,o); 
[Kf,Lf]=full_controller(t.eta,o);
Ks=m.K; 
Ls=m.L; 
p=plant_from_values(o.omega,o.gm,o.nth,o.g,o.omega/t.eta,o.Delta);
N=round(t.T/t.dt); 
tt=(0:N)*t.dt;
xd=zeros(4,N+1); 
xs = xd; 
xf = xd; 
hs = zeros(2,N+1);
xd(:,1)=[3;-2;0;0]; 
xs(:,1) = xd(:,1);
xf(:,1)=[2.4;-1.6;0;0]; 
hs(:,1)=[2.4;-1.6];
Cov=[p.D,p.S;p.S',1]; 
[U,E] = eig((Cov+Cov')/2);
root=U*diag(sqrt(max(0,diag(E))));

for k=1:N
    z=root*sqrt(t.dt)*randn(5,1); dw=z(1:4); dv=z(5);
    u=-Lf*xf(:,k); dy=p.C*xd(:,k)*t.dt+dv;
    innov=dy-p.C*xf(:,k)*t.dt;
    xd(:,k+1)=xd(:,k)+(p.A*xd(:,k)+p.B*u)*t.dt+dw;
    xf(:,k+1)=xf(:,k)+(p.A*xf(:,k)+p.B*u)*t.dt+Kf*innov;
    u=-Ls*hs(:,k); dy=p.C*xs(:,k)*t.dt+dv;
    innov=dy-m.Cr*hs(:,k)*t.dt;
    xs(:,k+1)=xs(:,k)+(p.A*xs(:,k)+p.B*u)*t.dt+dw;
    hs(:,k+1)=hs(:,k)+(m.Ar*hs(:,k)+m.Br*u)*t.dt+Ks*innov;
end

out = struct('t',tt,'full_state',xd,'static_state',xs,'full_estimate',xf, ...
    'static_estimate',hs,'full_error',xd(1:2,:)-xf(1:2,:), ...
    'static_error',xs(1:2,:)-hs);
f=figure('Color','w'); tiledlayout(2,2);
nexttile; plot(tt,xd(1,:),'k',tt,xf(1,:),'r--','LineWidth',.9); grid on;
title('Full dilated observer'); ylabel('q_m'); legend('True','Estimate');
nexttile; plot(tt,xs(1,:),'k',tt,hs(1,:),'b--','LineWidth',.9); grid on;
title('Static reduced observer'); legend('True','Estimate');
nexttile; plot(tt,out.full_error(1,:),'r'); grid on; title('Full position error'); xlabel('\omega_m t');
nexttile; plot(tt,out.static_error(1,:),'b'); grid on; title('Static position error'); xlabel('\omega_m t');
exportgraphics(f,[t.output_prefix '.png'],'Resolution',300);
end

function [n_eff,J]=fixed_eval(p,K,L,Q,R,is_full,varargin)
if is_full

    H=[p.A,-p.B*L; K*p.C,p.A-p.B*L-K*p.C];

else

    if isempty(varargin)

        r = build_static_from_plant(p); 

    else

        r=varargin{1};

    end

    H=[p.A,-p.B*L;K*p.C,r.Ar-r.Br*L-K*r.Cr];

end
G=[p.D,p.S*K';K*p.S',K*K']; G=(G+G')/2;
if max(real(eig(H)))>=-1e-8
    n_eff = NaN; 
    J = NaN; 
    return; 
end

X = lyap(H,G); 
X = (X+X')/2; 
Vx = X(1:4,1:4); 
Vh = X(5:end,5:end);
n_eff = sqrt(max(0,det(Vx(1:2,1:2))))-.5;
J = trace(Q*Vx) + trace((L'*R*L)*Vh);
end

function [K,L]=full_controller(eta,o)
p=plant_from_values(o.omega,o.gm,o.nth,o.g,o.omega/eta,o.Delta);
Omega = blkdiag([0 1;-1 0],[0 1;-1 0]); S=-.5*Omega*p.Gamma';
[V,K] = solve_filter_from_matrices(p.A,p.C,p.D,S);
[P,~,~]=icare(p.A,p.B,o.Q,o.R); L=o.R\(p.B'*P);
end

function p=plant_from_values(omega,gm,nth,g,gamma,Delta)
p.A=[0 omega 0 0;-omega -gm -g 0;0 0 -gamma/2 Delta;-g 0 -Delta -gamma/2];
p.B=[0;1;0;0]; p.C=[0 0 sqrt(2*gamma) 0];
p.Gamma = [0 0 0 sqrt(2*gamma)]; J=[0 1;-1 0];
Cc=p.C(3:4); Gc=p.Gamma(3:4); p.D=zeros(4,4);
mech=2*gm*(nth+.5); p.D(1,1)=mech; p.D(2,2)=mech+.5;
p.D(3:4,3:4)=.25*J*(Cc'*Cc+Gc'*Gc)*J';
p.S=-.5*blkdiag(J,J)*p.Gamma';
end

function r = build_static_from_plant(p)
gamma = -2*p.A(3,3); Delta = p.A(3,4); g=-p.A(2,3);
omega = p.A(1,2); gm=-p.A(2,2); eta = omega/gamma;
o = struct('omega',omega,'gm',gm,'nth',5,'g',g,'Delta',Delta,'Q',diag([15 15 .5 .5]),'R',1);
m = build_model(eta,o); r = struct('Ar',m.Ar,'Br',m.Br,'Cr',m.Cr);
end

function [V,K] = solve_filter_from_matrices(A,C,D,S)
F=A-S*C; Qf=.5*((D-S*S')+(D-S*S')');
[V,~,~]=icare(F',C',Qf,1); V=.5*(V+V'); K=V*C'+S;
end

function diagnostics=verify_structured_characteristic(A_cl,A_mm,A_mc,A_cm,A_cc,B_m,L,K,C_m,C_c,A_r,B_r,C_r,varargin)
 assert(isequal(size(A_cl),[6 6]) && isequal(size(A_cc),[2 2]));
 assert(isequal(size(K),[2 1]) && isequal(size(L),[1 2]));
 A0=[A_mm,-B_m*L;K*C_m,A_r-B_r*L-K*C_r];

 % General Schur complement: observer optical coupling K*C_c.
 test_s=[.23+.61i,-.42+1.13i,1.4+.31i,-.77+2.2i,2.3-1.7i];

 if ~isempty(varargin)

   ntest = varargin{1}; 
   offset = 0;

   if numel(varargin)>=2
       offset=varargin{2};
   end

   j=(1:ntest)';
   test_s = (.13+.19*mod(j+offset,13)) + 1i*(.27+.17*mod(3*j+offset,17));

 end

 relative_det_error = zeros(numel(test_s),1);
 relative_matrix_error = zeros(numel(test_s),1);
 a = -A_cc(1,1); 
 Delta = A_cc(1,2); 
 g = -A_mc(2,1);
 v = [0;g*g*Delta; -g*Delta*C_c(1)*K]; 
 e1 = [1;0;0;0];

 for j=1:numel(test_s)
  s = test_s(j); Rc=(s*eye(2)-A_cc)\eye(2);
  M0 = s*eye(4)-A0;
  M_exact=[s*eye(2)-A_mm-A_mc*Rc*A_cm, B_m*L; ...
      -K*(C_m+C_c*Rc*A_cm),s*eye(2)-A_r+B_r*L+K*C_r];
  d=(s+a)^2+Delta^2;
  M_rank=M0-v*e1.'/d;
  relative_matrix_error(j)=norm(M_exact-M_rank,'fro')/max(1,norm(M_exact,'fro'));
  
  % adj(M0) contraction computed by det(M0)*solve, not explicit inv/adj.
  scalar=e1.'*(M0\v);
  p_struct=d*det(M0)*(1-scalar/d);
  p_direct=det(s*eye(6)-A_cl);
  relative_det_error(j) = abs(p_direct-p_struct)/max([1,abs(p_direct),abs(p_struct)]);
 end

 diagnostics = struct('relative_det_error',relative_det_error,'relative_matrix_error',relative_matrix_error,'test_s',test_s);

end

function [eta_c,model]=find_crossing(o)
 etas=o.eta_scan; 
 aa = nan(size(etas));

 for i=1:numel(etas)
  m = build_model(etas(i),o); 
  aa(i) = max(real(eig(m.Acl)));
 end

 ix = find(aa(1:end-1)<0 & aa(2:end)>0,1,'first');

 if isempty(ix)

     error('No stable-to-unstable crossing in parameter scan.');

 end

 eta_c=fzero(@(e) spectral_alpha(e,o),etas(ix:ix+1),optimset('TolX',1e-12));
 model = build_model(eta_c,o);

end

function a = spectral_alpha(eta,o)

m = build_model(eta,o); 
a = max(real(eig(m.Acl)));

end

function val = boundary_objective(z,o)

 if z(1)<=0 || z(2)<=0

     val=1e8+sum(z.^2);
     return;

 end

 try
  m = build_model(z(1),o);
  p = structured_polynomial(1i*z(2),m);
  val = abs(p)^2;
 catch
  val=1e8;
 end
end

function p = structured_polynomial(s,m)
 A0=[m.Amm,-m.Bm*m.L;m.K*m.Cm,m.Ar-m.Br*m.L-m.K*m.Cr];
 a = -m.Acc(1,1); Delta = m.Acc(1,2); g=-m.Amc(2,1);
 v=[0;g^2*Delta;-g*Delta*m.Cc(1)*m.K];
 M0 = s*eye(4)-A0; d=(s+a)^2+Delta^2;
 % Numerically stable away from zeros of M0; test points are generic.
 p=d*det(M0)-det(M0)*([1 0 0 0]*(M0\v));
end

function mode=critical_diagnostics(ec,o)
 m = build_model(ec,o); [lam,v,w]=critical_mode(m.Acl);
 all_lam=eig(m.Acl); gap=min(abs(all_lam(abs(all_lam-lam)>1e-7)-lam));
 if isempty(gap),gap=0;end
 h=1e-5; mp = build_model(ec+h,o); mm = build_model(ec-h,o);
 Aprime=(mp.Acl-mm.Acl)/(2*h);
 deriv=w'*Aprime*v/(w'*v);
 lp=eig(mp.Acl); lm=eig(mm.Acl);
 [~,ip]=min(abs(lp-lam)); [~,im]=min(abs(lm-lam));
 deriv_fd=(lp(ip)-lm(im))/(2*h);
 beta = real(deriv);
 w=w/(conj(w'*v)); % normalize w'*v = 1
 q=real(w'*m.Dcl*w);
 Hv=m.H*v;
 coeff=(q/beta)*real(Hv*Hv'); coeff=(coeff+coeff')/2;
 mode = struct('lambda',lam,'beta',beta,'complex_derivative',deriv, ...
 'derivative_fd',deriv_fd,'derivative_rel_error',abs(deriv-deriv_fd)/max(1,abs(deriv)), ...
 'gap',gap,'q',q,'Hv_norm',norm(Hv),'coefficient',coeff,'v',v,'w',w);
end

function [lam,v,w]=critical_mode(A)
 [V,D]=eig(A); ls=diag(D); positive=find(imag(ls)>0);
 if isempty(positive),error('No oscillatory eigenvalue found.');end
 [~,ii] = max(real(ls(positive))); idx=positive(ii);
 lam=ls(idx); v=V(:,idx);
 [W,E]=eig(A'); [~,iw]=min(abs(diag(E)-conj(lam)));w=W(:,iw);
end

function m = build_model(eta,o)
 omega = o.omega; 
 gm=o.gm; 
 nth=o.nth; 
 g=o.g; 
 Delta = o.Delta; 
 gamma = omega/eta;
 J=[0 1;-1 0]; 
 Omega = blkdiag(J,J);
 A=[0 omega 0 0;-omega -gm -g 0;0 0 -gamma/2 Delta;-g 0 -Delta -gamma/2];
 B=[0;1;0;0]; C=[0 0 sqrt(2*gamma) 0];
 Gamma = [0 0 0 sqrt(2*gamma)]; 
 S=-.5*Omega*Gamma';
 D=zeros(4); mech=2*gm*(nth+.5); 
 D(1,1)=mech;
 D(2,2)=mech+.5;
 Cc=C(3:4); 
 Gc=Gamma(3:4);
 D(3:4,3:4)=.25*J*(Cc'*Cc+Gc'*Gc)*J';
 denom=gamma^2+4*Delta^2;
 Ar=[0 omega;-omega+4*g^2*Delta/denom -gm];
 Br=[0;1];
% Exact zero-frequency measurement Schur complement:
% Cr = Cm - Cc*Acc^{-1}*Acm = -4*g*sqrt(2*gamma)*Delta/denom [1 0]
Cr=[-4*g*sqrt(2*gamma)*Delta/denom 0];
 Gr=[-2*g*sqrt(2*gamma)*gamma/denom 0];
 Dr=diag([mech mech+.5])+.25*J*(Cr'*Cr+Gr'*Gr)*J';
 Sr=-.5*J*Gr';
 F=Ar-Sr*Cr; Qf=(Dr-Sr*Sr');Qf=(Qf+Qf')/2;
 [Vr,~,~]=icare(F',Cr',Qf,1); Vr=(Vr+Vr')/2;
 K=Vr*Cr'+Sr;
 [Pc,~,~]=icare(Ar,Br,o.Q(1:2,1:2),o.R);
 L=o.R\(Br'*Pc);
 Amm=A(1:2,1:2);Amc=A(1:2,3:4);Acm=A(3:4,1:2);Acc=A(3:4,3:4);
 Bm=B(1:2); Cm=C(1:2); Cc=C(3:4);
 Acl=[Amm Amc -Bm*L; Acm Acc zeros(2);K*Cm K*Cc Ar-Br*L-K*Cr];
 % Plant process noise and measurement noise, correlated via S.
 Dcl=[D,S*K';K*S',K*K']; Dcl=(Dcl+Dcl')/2;
 H=[eye(2) zeros(2) -eye(2)];
 assert(min(eig(Dcl))>-1e-9,'Joint noise covariance not PSD');
 m = struct('A',A,'Amm',Amm,'Amc',Amc,'Acm',Acm,'Acc',Acc, ...
 'Bm',Bm,'L',L,'K',K,'Cm',Cm,'Cc',Cc,'Ar',Ar,'Br',Br,'Cr',Cr, ...
 'Acl',Acl,'Dcl',Dcl,'H',H,'Vr',Vr);
end


function U=latin_hypercube_local(N,d)
% Toolbox-free stratified Latin hypercube with independent random permutations.
U=zeros(N,d);
for j=1:d
    U(:,j)=((randperm(N)'-1)+rand(N,1))/N;
end
end

function [crossings,scan_status] = all_crossings(o,study)
eta = logspace(log10(study.eta_min),log10(study.eta_max),study.scan_points);
a = nan(size(eta));

    for j=1:numel(eta)
        try
            a(j) = spectral_alpha(eta(j),o);
        catch
            a(j) = NaN;
        end
    end

crossings = struct('eta',{},'direction',{},'alpha_left',{},'alpha_right',{});

    for j=1:numel(eta)-1
        if ~isfinite(a(j)) || ~isfinite(a(j+1))
            continue;
        end
    
        if ~(a(j)*a(j+1)<0)
            continue;
        end
        
        try
            ec=fzero(@(x)spectral_alpha(x,o),[eta(j),eta(j+1)],optimset('TolX',1e-12));
    
            if ~isempty(crossings) && abs(ec-crossings(end).eta)<1e-7
    
                continue;
    
            end
    
            direction = sign(a(j+1)-a(j));
            crossings(end+1) = struct('eta',ec,'direction',direction,'alpha_left',a(j),'alpha_right',a(j+1));
    
        catch
            % Bracket failures are retained through scan_status if no roots found.
        end
    end

    if any(~isfinite(a))
        scan_status='INCOMPLETE_SCAN_SOLVER_FAILURE';
    elseif isempty(crossings)
        if all(a<0),scan_status='STABLE_NO_CROSSING';
        elseif all(a>0),scan_status='UNSTABLE_NO_CROSSING';
        else
            scan_status='NO_BRACKETED_CROSSING';
        end
    else
        scan_status='CROSSINGS_FOUND';
    end

end

function [row,cv] = audit_crossing(case_id,cross_id,cr,o,study)
eta = cr.eta; m = build_model(eta,o);
ls=eig(m.Acl);
[~,idx]=min(abs(real(ls)));
lam=ls(idx);
if imag(lam)<0, [~,idx]=min(abs(ls-conj(lam)));lam=ls(idx);end
[V,E]=eig(m.Acl); eigenvalues=diag(E);
[~,iv]=min(abs(eigenvalues-lam));v=V(:,iv);lam=eigenvalues(iv);
[W,EW]=eig(m.Acl');[~,iw]=min(abs(diag(EW)-conj(lam)));w=W(:,iw);
overlap=w'*v;
gap=min(abs(eigenvalues([1:iv-1,iv+1:end])-lam));
eigcond=norm(v)*norm(w)/abs(overlap);
w=w/conj(overlap);
h = max(1e-6,eta*1e-5);
mp = build_model(eta+h,o);
mm = build_model(eta-h,o);
Ap=(mp.Acl-mm.Acl)/(2*h);
deriv=w'*Ap*v;
beta = real(deriv);
q=real(w'*m.Dcl*w);hv=m.H*v;
% Crossing orientation: stable side is eta - sign(beta)*distance.
side = sign(beta);
qualified = abs(imag(lam))>1e-7 && gap>1e-6 && abs(beta)>1e-6 ...
    && q>1e-12 && norm(hv)>1e-10 && isfinite(eigcond);
status='QUALIFIED';
if ~qualified
    status='DEGENERATE_OR_UNEXCITED';
end

root_res = abs(det(1i*abs(imag(lam))*eye(6)-m.Acl)) / max(1,norm(m.Acl,'fro')^6);

if root_res>study.root_tol
    status='ROOT_RESIDUAL_FAIL';
end

cv = table();
final_err = NaN;
order = NaN;
max_lyap = NaN;
if strcmp(status,'QUALIFIED')
    coefficient=(q/abs(beta))*real(hv*hv');
    coeff_norm=norm(coefficient,'fro');
    errors=nan(numel(study.k),1); distances=10.^(-study.k(:));
    lyaps=nan(size(errors));actual=nan(size(errors));prnorm=nan(size(errors));
    for j=1:numel(distances)
        dist=distances(j); ep=eta-side*dist;
        if ep<=0,continue;end
        try
            mj = build_model(ep,o);
            if max(real(eig(mj.Acl)))>=0,continue;end
            X=lyap(mj.Acl,mj.Dcl);X=(X+X')/2;
            Pa = mj.H*X*mj.H';
            lyaps(j)=norm(mj.Acl*X+X*mj.Acl'+mj.Dcl,'fro')/max(1,norm(mj.Dcl,'fro'));
            actual(j)=norm(Pa,'fro');prnorm(j)=norm(mj.Vr,'fro');
            errors(j)=norm(dist*Pa-coefficient,'fro')/coeff_norm;
        catch
            continue
        end
    end
    valid=find(isfinite(errors)&errors>0&lyaps<study.lyap_tol);
    if numel(valid)>=2
        final_err=errors(valid(end));
        order=log(errors(valid(end-1))/errors(valid(end))) / ...
            log(distances(valid(end-1))/distances(valid(end)));
    end
    max_lyap = max(lyaps,[],'omitnan');

    if isempty(valid)

        status='COVARIANCE_NUMERIC_FAILURE';

    elseif final_err>study.asym_target
        
        status='ASYMPTOTIC_TOLERANCE_NOT_MET';
    end

    cv = table(repmat(case_id,numel(distances),1),repmat(cross_id,numel(distances),1),distances,errors,lyaps, ...
        actual ,prnorm, 'VariableNames', {'case_id','crossing_id','distance','relative_matrix_error', ...
        'relative_lyapunov_residual', 'actual_covariance_norm', 'reduced_riccati_norm'});
else
    coeff_norm = NaN;
end
row = table(case_id,cross_id,eta,real(lam),imag(lam),beta,side,gap,eigcond, ...
    q,norm(hv),coeff_norm,root_res,final_err,order,max_lyap,{status}, ...
    'VariableNames',{'case_id','crossing_id','eta_critical','lambda_real', ...
    'lambda_imag','beta','stable_side_sign','spectral_gap','eigenvalue_condition', ...
    'noise_excitation','error_projection_norm','coefficient_norm','root_residual', ...
    'final_asymptotic_error','convergence_order','max_lyapunov_residual','status'});
end
