% =========================================================================
% QuadCable: LPV-MPC versus gain-scheduled LQI (GS-LQI)
% Copyright (c) 2026 Jasem Tamimi / Palestine Polytechnic University (PPU).
% All rights reserved.
% Department of Mechanical Engineering, Hebron, Palestine.
% =========================================================================
% PURPOSE: Reproduce the four manuscript scenarios with two controllers on
% one nonlinear plant, one nominal scheduling grid and identical references.
% DRAFT FOR AUTHOR APPROVAL: common settings follow the supplied MPC CODE,
% not the conflicting values in the manuscript. GS-LQI keeps its original
% Qx, Ru, Qi and integral-update law; no anti-windup or retuning is added.
% Requires MATLAB R2019b or later, Optimization Toolbox, Control System Toolbox.
% Run this script directly. Results remain in ALL and figures are displayed.
% EPS and CSV export enabled by default; a writable fallback is used.
% Revision: shared bottom controller legend, script-relative export, consolidated metrics.
% State X=[x y z phi psi u v dx dy dz dphi dpsi du dv]'; SI units.
% Input tau: four positive drum torques [N m]; ideal tension T=tau/r [N].
% MPC uses frozen scheduling over N steps, with input bounds only.
% IMPORTANT: the inherited nonlinear model has not yet been independently
% audited. Infeasible grid trims retain the original clipped pseudoinverse
% fallback by default for regression; these are NOT true equilibria.
% Set RUN.feasible_grid_only=true to investigate excluding these nodes.
% Timing: online controller incl. scheduling, excluding plant integration.
% =========================================================================
clear; clc; close all;

set(groot,'defaultAxesTickLabelInterpreter','latex');
set(groot,'defaultLegendInterpreter','latex');
set(groot,'defaultTextInterpreter','latex');

%% =========================
% USER SETTINGS
% =========================
RUN.scenarios = [1 2 3 4];
RUN.plot_time = true;
RUN.plot_3d   = false; % optional separate 3D views
RUN.feasible_grid_only = false; % legacy MPC grid for initial regression
RUN.export = true; % EPS figures and consolidated metrics
% Save beside this script, regardless of the current MATLAB working folder.
RUN.script_dir = fileparts(mfilename('fullpath'));
if isempty(RUN.script_dir), RUN.script_dir = pwd; end
RUN.output_dir = fullfile(RUN.script_dir,'QuadCable_Comparison_Results');
RUN.plot_tension_single = false;   % set true to plot one tension figure per scenario
RUN.plot_tension_group  = true;    % grouped 2x2 tension figures after all scenarios

STYLE.LINE_LW   = 1.9;
STYLE.AXES_LW   = 1.0;
STYLE.TITLE_FS  = 18;
STYLE.LABEL_FS  = 16;
STYLE.LEGEND_FS = 13;

%% =========================
% BASE PARAMETERS
% =========================
P0.a=2.0; P0.b=2.0; P0.h=1.5;
P0.M=3.0; P0.lG=0.35; P0.lC=0.70;
P0.R=0.02; P0.mb=0.15;
P0.lCR=P0.lC+P0.R;
P0.Ix=0.1; P0.Iy=0.1; P0.Iz=0.05;
P0.Ib=(2/5)*P0.mb*P0.R^2;
P0.r=0.02; P0.g=9.81;
P0.tau_min=0.03; P0.tau_max=0.65;
P0.rotstate=[0;0];
P0.ballstate=[0;0];
P0.cu=0.5; P0.cv=0.5;

sim.Ts=0.025; sim.Tsim=30.0; sim.tspan=0:sim.Ts:sim.Tsim;

nx=14; nu=4;

%% =========================
% WEIGHTS
% =========================
 Qx = diag([100,100,100,2400,2400,1200,1200,10,10,10,50,50,80,80]);
% Ru = 0.05*eye(4);
%Qx = diag([120,120,120,4200,4200,2600,2600,25,25,12,140,140,220,220]);
Ru = 0.05*eye(4);

mpc.N = 25;
mpc.use_terminal_lqr = true;
mpc.use_rate_constraints = false;
mpc.du_max = 0.12;
% 
%% =========================
% MPC SETTINGS
% =========================
% mpc.N=25;
% mpc.use_terminal_lqr=true;
% mpc.use_rate_constraints=true;
% mpc.du_max=0.5;

try
    mpc.qp_opts = optimoptions('quadprog','Display','off',...
        'Algorithm','interior-point-convex',...
        'MaxIterations',200,...
        'OptimalityTolerance',1e-8);
    mpc.solver_name = 'quadprog';
    mpc.algorithm_name = 'interior-point-convex';
catch
    mpc.qp_opts = optimoptions('quadprog','Display','off',...
        'Algorithm','active-set',...
        'MaxIterations',200,...
        'OptimalityTolerance',1e-8);
    mpc.solver_name = 'quadprog';
    mpc.algorithm_name = 'active-set';
end

% Fill this with the actual machine used for the manuscript
mpc.hardware = sprintf('MATLAB %s | %s | %s',version,computer,getenv('PROCESSOR_IDENTIFIER'));
mpc.nx = nx;
mpc.nu = nu;
mpc.Ts = sim.Ts;

%% =========================
% SCHEDULING GRID (MPC only: Ad, Bd, xeq, ueq, Pterm)
% =========================
x_nodes = linspace(0.1,1.9,20);
y_nodes = linspace(0.1,1.9,20);
z_nodes = linspace(0.1,1.4,10);

[Xg,Yg,Zg]=ndgrid(x_nodes,y_nodes,z_nodes);
rho_grid=[Xg(:),Yg(:),Zg(:)];
N_nodes=size(rho_grid,1);

Ad_grid=zeros(nx,nx,N_nodes);
Bd_grid=zeros(nx,nu,N_nodes);
Xeq_grid=zeros(nx,N_nodes);
Ueq_grid=zeros(nu,N_nodes);
Pterm_grid=zeros(nx,nx,N_nodes);
Kaug_grid=zeros(nu,nx+3,N_nodes);
QxL=diag([100,100,100,2400,2000,1200,1200,10,10,10,50,50,80,80]);
Qi=diag([100,100,100]); Qaug=blkdiag(QxL,Qi);
Cp=[eye(3),zeros(3,nx-3)];
trim_residual=zeros(N_nodes,1); trim_ok=false(N_nodes,1);
lqi_ok=false(N_nodes,1); terminal_ok=false(N_nodes,1);
grid_clock=tic;

interp.Knear=27;

fprintf('Building MPC grid (%d nodes): trim + linearize + discretize + Pterm...\n',N_nodes);
for i=1:N_nodes
    rho=rho_grid(i,:)';
    Xeq=[rho; zeros(4,1); zeros(7,1)];
    Xeq_grid(:,i)=Xeq;

    [Ueq,trim_ok(i)] = cb_trim_tau_qp(Xeq,P0,mpc.qp_opts);
    trim_residual(i)=norm(plant_dynamics(0,Xeq,Ueq,P0),inf);
    Ueq_grid(:,i)=Ueq;

    A=zeros(nx,nx); B=zeros(nx,nu); h=1e-8;
    for j=1:nx
        dx=zeros(nx,1); dx(j)=1i*h;
        A(:,j)=imag(plant_dynamics(0,Xeq+dx,Ueq,P0))/h;
    end
    for j=1:nu
        du=zeros(nu,1); du(j)=1i*h;
        B(:,j)=imag(plant_dynamics(0,Xeq,Ueq+du,P0))/h;
    end

    [Ad,Bd]=c2d_exact_zoh(A,B,sim.Ts);
    Ad_grid(:,:,i)=Ad; Bd_grid(:,:,i)=Bd;

    if mpc.use_terminal_lqr
        try
            [~,Pterm,~]=dlqr(Ad,Bd,Qx,Ru); terminal_ok(i)=true;
        catch
            Pterm=Qx;
        end
    else
        Pterm=Qx;
    end
    Pterm_grid(:,:,i)=Pterm;
    Aaug=[Ad,zeros(nx,3);sim.Ts*Cp,eye(3)];
    Baug=[Bd;zeros(3,nu)];
    try
        Kaug_grid(:,:,i)=dlqr(Aaug,Baug,Qaug,Ru);
        lqi_ok(i)=true;
    catch ME
        warning('QuadCable:LQIDesign','Node %d: %s',i,ME.message);
    end
end
grid_time=toc(grid_clock);
GRID_AUDIT=table(rho_grid(:,1),rho_grid(:,2),rho_grid(:,3),trim_ok,trim_residual,lqi_ok,terminal_ok,...
 'VariableNames',{'x','y','z','TrimQP_OK','TrimResidualInf','LQI_OK','TerminalLQR_OK'});
valid=trim_ok & trim_residual<1e-6;
fprintf('Grid: %d nodes, %d non-equilibrium trims, %d failed LQI designs, %d terminal fallbacks; %.3f s\n',N_nodes,sum(~valid),sum(~lqi_ok),sum(~terminal_ok),grid_time);
if any(~lqi_ok), error('GS-LQI gain design failed; inspect GRID_AUDIT before comparing.'); end
if RUN.feasible_grid_only
    assert(any(valid),'No feasible grid nodes.');
    rho_grid=rho_grid(valid,:); Ad_grid=Ad_grid(:,:,valid); Bd_grid=Bd_grid(:,:,valid);
    Xeq_grid=Xeq_grid(:,valid); Ueq_grid=Ueq_grid(:,valid);
    Pterm_grid=Pterm_grid(:,:,valid); Kaug_grid=Kaug_grid(:,:,valid);
end
interp.Knear=min(interp.Knear,size(rho_grid,1));
if any(~valid) && ~RUN.feasible_grid_only
    fprintf('Grid note: non-equilibrium nodes retained for legacy comparison; results remain provisional.\n');
end


%% Run identical scenarios independently for each controller
ALL=struct();
ALL_METRICS=table(); % consolidated results, also retained in workspace
if RUN.export
    [RUN.output_dir,RUN.export]=prepare_output_dir(RUN.output_dir);
end
for sid=RUN.scenarios(:)'
    [P,scen]=scenario_params(P0,sid);
    t_ref=0:sim.Ts:(sim.Tsim+mpc.N*sim.Ts);
    [pref_tab,vref_tab]=build_ref_table(t_ref,P,scen);
    X0=scenario_initial_state(P,scen);
    M=simulate_one_mpc(sim,P,scen,X0,rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Pterm_grid,interp,Qx,Ru,mpc,pref_tab,vref_tab);
    L=simulate_one_lqi(sim,P,scen,X0,rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Kaug_grid,interp,pref_tab,vref_tab);
    assert(isequal(M.R_out,L.R_out),'Reference mismatch');
    A=metrics_common(sim,M.X_MPC,M.U_MPC,M.U_applied,M.R_out,P,M.online_time);
    B=metrics_common(sim,L.X_LQI,L.U_LQI,L.U_applied,L.R_out,P,L.online_time);
    C=table(A.Metric,A.Value,B.Value,'VariableNames',{'Metric','LPV_MPC','GS_LQI'});
    C=[C; cell2table({'MPC avg solve time [ms]',sprintf('%.3f',1000*M.mpc_timing.avg_time_s),'N/A';...
       'MPC max solve time [ms]',sprintf('%.3f',1000*M.mpc_timing.max_time_s),'N/A';...
       'QP success rate [%]',sprintf('%.2f',M.mpc_timing.success_rate_pct),'N/A';...
       'LQI pre-clipping saturation count','N/A',sprintf('%d',L.sat_count)},'VariableNames',C.Properties.VariableNames)];
    Cs=addvars(C,repmat(sid,height(C),1),'Before',1,'NewVariableNames','Scenario');
    if isempty(ALL_METRICS), ALL_METRICS=Cs; else, ALL_METRICS=[ALL_METRICS; Cs]; end
    ALL(sid).MPC=M; ALL(sid).LQI=L; ALL(sid).metrics=C; ALL(sid).P=P; ALL(sid).scen=scen;
    fprintf('\n%s: comparison metrics\n',scen.name); disp(C);
    if RUN.export
        try
            writetable(ALL_METRICS,fullfile(RUN.output_dir,'All_Scenarios_Metrics.csv'));
            writetable(C,fullfile(RUN.output_dir,sprintf('Scenario%d_metrics.csv',sid)));
        catch ME
            warning('QuadCable:ExportFailed','Metrics export failed: %s',ME.message);
        end
    end
    if RUN.plot_time
        plot_comparison(sim,M,L,scen,STYLE);
        export_current(RUN,sprintf('QuadCableSen%d',sid));
    end
    if RUN.plot_tension_single
        figure('Name',scen.name,'Position',[100 100 1100 700],'Color','w');
        lay=tiledlayout(1,1,'Padding','compact'); nexttile;
        tension_panel(sim,M,L,scen,STYLE); controller_footer(lay,STYLE,false); export_current(RUN,sprintf('TensionSen%d',sid));
    end
    if RUN.plot_3d
        plot_3d_control_fig_mpc(M,P,scen,STYLE); export_current(RUN,sprintf('MPC3D_S%d',sid));
        plot_3d_control_fig_lqi(L,P,scen,STYLE); export_current(RUN,sprintf('LQI3D_S%d',sid));
    end
end
if RUN.plot_tension_group
    for first=1:4:numel(RUN.scenarios)
        figure('Name','Grouped cable tensions','Position',[100 80 1400 920],'Color','w');
        lay=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
        for j=first:min(first+3,numel(RUN.scenarios))
            sid=RUN.scenarios(j); nexttile;
            tension_panel(sim,ALL(sid).MPC,ALL(sid).LQI,ALL(sid).scen,STYLE);
        end
        controller_footer(lay,STYLE,false);
        if first==1, export_current(RUN,'TentionAllSen');
        else, export_current(RUN,sprintf('TentionAllSen_%d',first)); end
    end
end
if RUN.export
    try
        writetable(GRID_AUDIT,fullfile(RUN.output_dir,'GridAudit.csv'));
        save(fullfile(RUN.output_dir,'QuadCableComparison.mat'),'ALL','RUN','P0','sim','mpc','Qx','QxL','Ru','Qi','interp','GRID_AUDIT','grid_time','ALL_METRICS');
    catch ME
        warning('QuadCable:ExportFailed','Final export failed: %s',ME.message);
    end
    fprintf('\nResults folder: %s\n',RUN.output_dir);
    fprintf('Return All_Scenarios_Metrics.csv and optionally QuadCableComparison.mat for analysis.\n');
end

function out = simulate_one_mpc(sim,P,scen,X0,...
    rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Pterm_grid,interp,Qx,Ru,mpc,pref_tab,vref_tab)

    nx=14; nu=4;
    Nsim=numel(sim.tspan);

    X_MPC=zeros(Nsim,nx);
    U_MPC=zeros(Nsim,nu);
    T_MPC=zeros(Nsim,nu);
    R_out=zeros(Nsim,3);

    solve_time = zeros(Nsim,1);
    online_time=zeros(Nsim,1); U_applied=zeros(Nsim,nu);
    solve_success = false(Nsim,1);

    DU_prev=zeros(mpc.N*nu,1);
    active_count_MPC=0;
    xM=X0;

    for k=1:Nsim
        t=sim.tspan(k);
        assert(all(isfinite(xM)),'Nonfinite MPC state at sample %d',k);

        pref=pref_tab(:,k);
        R_out(k,:)=pref';

        online_clock=tic;
        rhoM=xM(1:3);
        [AdM,BdM,xeqM,ueqM,PtermM]=interp_lpv_with_Pterm(rhoM,rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Pterm_grid,interp);

        t0 = tic;
        [tauM,DU_prev,hit,ok]=lpv_mpc_control_fast(k,xM,DU_prev,AdM,BdM,xeqM,ueqM,P,mpc,Qx,Ru,PtermM,pref_tab,vref_tab);
        solve_time(k) = toc(t0);
        solve_success(k) = ok;

        active_count_MPC = active_count_MPC + hit;

        tauM = min(max(tauM,P.tau_min),P.tau_max);
        online_time(k)=toc(online_clock);
        X_MPC(k,:)=xM';
        U_MPC(k,:)=tauM';
        T_MPC(k,:)=tauM(:)'/P.r;

        tauM_app = apply_disturbances(t,tauM,scen);
        U_applied(k,:)=tauM_app';
        if k==Nsim, break; end
        xM = rk4_step(@(tt,xx) plant_dynamics(tt,xx,tauM_app,P), t, xM, sim.Ts);

        if scen.id==3 && scen.ball_offset_enable && abs(t-scen.t_ball_offset)<=0.5*sim.Ts
            xM(6)=xM(6)+scen.ball_offset_u;
        end
    end

    out.online_time=online_time; out.U_applied=U_applied;
    out.X_MPC=X_MPC;
    out.U_MPC=U_MPC;
    out.T_MPC=T_MPC;
    out.R_out=R_out;

    out.mpc_timing.solve_time = solve_time;
    out.mpc_timing.avg_time_s = mean(solve_time);
    out.mpc_timing.max_time_s = max(solve_time);
    out.mpc_timing.min_time_s = min(solve_time);
    out.mpc_timing.success_rate_pct = 100*mean(solve_success);
    out.mpc_timing.num_success = sum(solve_success);
    out.mpc_timing.num_calls = numel(solve_success);

    out.mpc_info.solver = mpc.solver_name;
    out.mpc_info.algorithm = mpc.algorithm_name;
    out.mpc_info.hardware = mpc.hardware;
    out.mpc_info.horizon_steps = mpc.N;
    out.mpc_info.horizon_time_s = mpc.N*sim.Ts;
    out.mpc_info.sample_time_s = sim.Ts;
    out.mpc_info.nx = nx;
    out.mpc_info.nu = nu;
    out.mpc_info.max_iterations = mpc.qp_opts.MaxIterations;
    out.mpc_info.optimality_tolerance = mpc.qp_opts.OptimalityTolerance;
    out.mpc_info.rate_constraints = mpc.use_rate_constraints;
    out.mpc_info.du_max = mpc.du_max;

    out.metrics=compute_metrics_mpc(sim.tspan,X_MPC,U_MPC,T_MPC,R_out,active_count_MPC,out.mpc_timing);

    disp_mpc_run_summary(out,scen);
end

function out = simulate_one_lqi(sim,P,scen,X0,...
    rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Kaug_grid,interp,pref_tab,vref_tab)

    nx=14; nu=4; ny_int=3;
    Nsim=numel(sim.tspan);

    X_LQI=zeros(Nsim,nx); U_LQI=zeros(Nsim,nu);
    R_out=zeros(Nsim,3);

    online_time=zeros(Nsim,1); U_applied=zeros(Nsim,nu);
    eta=zeros(ny_int,1);
    sat_count_LQI=0;
    xL=X0;

    for k=1:Nsim
        t=sim.tspan(k);
        assert(all(isfinite(xL)),'Nonfinite LQI state at sample %d',k);

        pref=pref_tab(:,k);
        vref=vref_tab(:,k);
        xref=[pref; zeros(4,1); vref; zeros(4,1)];
        R_out(k,:)=pref';

        online_clock=tic;
        rhoL=xL(1:3);
        [~,~,xeqL,ueqL,KaugL]=interp_scheduled_all_aug(rhoL,rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Kaug_grid,interp);

        dxL=xL-xeqL;
        dxrefL=xref-xeqL;
        eta=eta + sim.Ts*(xL(1:3)-pref);
        z_aug=[dxL-dxrefL; eta];

        duL = -KaugL*z_aug;
        tauL = ueqL + duL;
        tauL = min(max(tauL,P.tau_min),P.tau_max);
        sat_count_LQI = sat_count_LQI + any(abs(tauL-(ueqL+duL))>1e-10);

        online_time(k)=toc(online_clock);
        X_LQI(k,:)=xL'; U_LQI(k,:)=tauL';

        tauL_app = apply_disturbances(t,tauL,scen);
        U_applied(k,:)=tauL_app';
        if k==Nsim, break; end
        xL = rk4_step(@(tt,xx) plant_dynamics(tt,xx,tauL_app,P), t, xL, sim.Ts);

        if scen.id==3 && scen.ball_offset_enable && abs(t-scen.t_ball_offset)<=0.5*sim.Ts
            xL(6)=xL(6)+scen.ball_offset_u;
        end
    end

    out.online_time=online_time; out.U_applied=U_applied; out.sat_count=sat_count_LQI;
    out.X_LQI=X_LQI;
    out.U_LQI=U_LQI; out.T_LQI=U_LQI/P.r;
    out.R_out=R_out;
    out.metrics=compute_metrics_lqi(sim.tspan,X_LQI,U_LQI,R_out,sat_count_LQI);
end

function [tau_eq,ok] = cb_trim_tau_qp(Xeq,P,qp_opts)
    q=Xeq(1:7); dq=Xeq(8:14);
    [~,~,G,B]=nonlinear_matrices(q,dq,P);
    B3=B(1:3,:); G3=G(1:3);

    H=2*eye(4); f=zeros(4,1);
    lb=P.tau_min*ones(4,1); ub=P.tau_max*ones(4,1);
    [tau_eq,~,ef]=quadprog(H,f,[],[],B3,G3,lb,ub,[],qp_opts);
    ok=ef>0 && numel(tau_eq)==4 && all(isfinite(tau_eq));
    if ~ok
        tau_eq=pinv(B3)*G3;
        tau_eq=min(max(tau_eq,lb),ub);
    end
end

function [P,scen]=scenario_params(P0,sid)
    P=P0;
    scen=struct(); scen.id=sid;

    switch sid
        case 1
            scen.name='Scenario 1: Nominal point-to-point';
            scen.ref_type='p2p_5th';
%             scen.p0=[1;1;1];
%             scen.pf=[1.4;1.4;1];
            scen.p0=[1.2;0.2;0.9];
            scen.pf=[0.3;1.3;0.9];
            P.p0=scen.p0; P.pf=scen.pf; P.T_move=5.0;
            scen.torque_impulse_enable=false;
            scen.ball_offset_enable=false;

        case 2
            scen.name='Scenario 2: Continuous 3D tracking';
            scen.ref_type='helix';
            scen.p0=[1.0;1.0;0.9];
            scen.pf=scen.p0;
            scen.helix=struct('xc',1.0,'yc',1.0,'Ax',0.4,'Ay',0.4,'w',0.4,'Az',0.15,'wz',0.8,'z0',0.9);
            scen.torque_impulse_enable=false;
            scen.ball_offset_enable=false;

        case 3
            scen.name='Scenario 3: Disturbance rejection';
            scen.ref_type='p2p_5th';
            scen.p0=[1.2;0.2;0.9];
            scen.pf=[0.3;1.3;0.9];
%             scen.p0=[1.2;0.4;0.9];
%             scen.pf=[0.4;1.3;0.9];
            P.p0=scen.p0; P.pf=scen.pf; P.T_move=5.0;

            scen.torque_impulse_enable=true;
            scen.t_imp=10.0; scen.t_imp_dur=0.10;
            scen.tau_imp=[0.01; 0.01; 0.0; 0.0];

            scen.ball_offset_enable=true;
            scen.t_ball_offset=10.0;
            scen.ball_offset_u=0.03;

        case 4
            scen.name='Scenario 4: Uncertainty + tight bounds';
            scen.ref_type='p2p_5th';
            scen.p0=[1.2;0.2;0.9];
            scen.pf=[0.3;1.3;0.9];
            P.p0=scen.p0; P.pf=scen.pf; P.T_move=5.0;

            P.M = 0.95*P.M;
            P.mb = 1.05*P.mb;
            P.Ib = (2/5)*P.mb*P.R^2;

            tau_span = P0.tau_max - P0.tau_min;
            P.tau_min = P0.tau_min + 0.02*tau_span;
            P.tau_max = P0.tau_max - 0.02*tau_span;

            scen.torque_impulse_enable=false;
            scen.ball_offset_enable=false;

        case 5
            scen.name='Scenario 5: Large-angle recovery';
            scen.ref_type='hold';
            scen.p0=[1.0;1.0;0.9];
            scen.pf=scen.p0;
            scen.phi0_deg=12; scen.psi0_deg=-12;
            scen.torque_impulse_enable=false;
            scen.ball_offset_enable=false;

        otherwise
            error('Unknown scenario id.');
    end
end

function X0 = scenario_initial_state(P,scen)
    if scen.id==5
        phi0=deg2rad(scen.phi0_deg);
        psi0=deg2rad(scen.psi0_deg);
    else
        phi0=deg2rad(P.rotstate(1));
        psi0=deg2rad(P.rotstate(2));
    end
    X0=[scen.p0; phi0; psi0; P.ballstate; zeros(7,1)];
end

function [pref_tab,vref_tab]=build_ref_table(t_vec,P,scen)
    Nt=numel(t_vec);
    pref_tab=zeros(3,Nt);
    vref_tab=zeros(3,Nt);
    for k=1:Nt
        [p,v]=scenario_ref(t_vec(k),P,scen);
        pref_tab(:,k)=p;
        vref_tab(:,k)=v;
    end
end

function [p,v]=scenario_ref(t,P,scen)
    switch scen.ref_type
        case 'p2p_5th'
            if t < P.T_move
                s = t/P.T_move;
                poly  = 10*s^3 - 15*s^4 + 6*s^5;
                dpoly = (30*s^2 - 60*s^3 + 30*s^4)/P.T_move;
            else
                poly=1; dpoly=0;
            end
            p = P.p0 + (P.pf-P.p0)*poly;
            v = (P.pf-P.p0)*dpoly;

        case 'helix'
            h=scen.helix;
            p=[h.xc + h.Ax*cos(h.w*t);
               h.yc + h.Ay*sin(h.w*t);
               h.z0 + h.Az*sin(h.wz*t)];
            v=[-h.Ax*h.w*sin(h.w*t);
                h.Ay*h.w*cos(h.w*t);
                h.Az*h.wz*cos(h.wz*t)];

        case 'hold'
            p=scen.p0;
            v=zeros(3,1);

        otherwise
            error('Unknown ref_type.');
    end
end

%% =========================================================================
% CLOSED-LOOP SIMULATION (MPC only)
% =========================================================================

function tau_app = apply_disturbances(t,tau,scen)
    tau_app=tau;
    if scen.id==3 && scen.torque_impulse_enable
        if t>=scen.t_imp && t<=scen.t_imp+scen.t_imp_dur
            tau_app = tau_app + scen.tau_imp;
        end
    end
end

%% =========================================================================
% PLOTTING
% =========================================================================

function style_axes(STYLE)
    ax=gca;
    ax.LineWidth=STYLE.AXES_LW;
    ax.FontSize=STYLE.LABEL_FS;
end

function plot_3d_control_fig_mpc(out,P,scen,STYLE)
    X=out.X_MPC; U=out.U_MPC; R=out.R_out;
    tau_mag=vecnorm(U,2,2);
    c=(tau_mag-min(tau_mag))./(max(tau_mag)-min(tau_mag)+1e-9);
    sat_idx=any(abs(U) >= (P.tau_max-1e-5),2);

    figure('Name',[scen.name ' - 3D control effort'],'Position',[120,80,980,760]);
    hold on; grid on; box on;

    plot3(R(:,1),R(:,2),R(:,3),'k--','LineWidth',2.0);
    scatter3(X(:,1),X(:,2),X(:,3),24,c,'filled');

    if any(sat_idx)
        plot3(X(sat_idx,1),X(sat_idx,2),X(sat_idx,3),'ro','MarkerSize',5,'LineWidth',1.2);
    end

    draw_workspace_box(P);
    colormap(jet);
    cb = colorbar;
    cb.Label.String = 'Normalized control effort ||tau||_2';
    cb.Label.Interpreter = 'none';
    cb.FontSize = STYLE.LABEL_FS;

    xlabel('$x$ [m]','FontSize',STYLE.LABEL_FS);
    ylabel('$y$ [m]','FontSize',STYLE.LABEL_FS);
    zlabel('$z$ [m]','FontSize',STYLE.LABEL_FS);
    title('\textbf{3D trajectory with control intensity}','FontSize',STYLE.TITLE_FS);
    axis equal; view(35,25);

    ax=gca; ax.LineWidth=STYLE.AXES_LW; ax.FontSize=STYLE.LABEL_FS;
    if any(sat_idx)
        legend({'Reference','MPC (colored)','Saturation'},'Interpreter','latex','FontSize',STYLE.LEGEND_FS,'Location','best');
    else
        legend({'Reference','MPC (colored)'},'Interpreter','latex','FontSize',STYLE.LEGEND_FS,'Location','best');
    end
end

function draw_workspace_box(P)
    x0=0; x1=P.a; y0=0; y1=P.b; z0=0; z1=P.h;
    plot3([x0 x1 x1 x0 x0],[y0 y0 y1 y1 y0],[z0 z0 z0 z0 z0],'k:','LineWidth',1.0);
    plot3([x0 x1 x1 x0 x0],[y0 y0 y1 y1 y0],[z1 z1 z1 z1 z1],'k:','LineWidth',1.0);
    plot3([x0 x0],[y0 y0],[z0 z1],'k:','LineWidth',1.0);
    plot3([x1 x1],[y0 y0],[z0 z1],'k:','LineWidth',1.0);
    plot3([x1 x1],[y1 y1],[z0 z1],'k:','LineWidth',1.0);
    plot3([x0 x0],[y1 y1],[z0 z1],'k:','LineWidth',1.0);
end

%% =========================================================================
% INTERPOLATION
% =========================================================================

function [Ad,Bd,xeq,ueq,Pterm]=interp_lpv_with_Pterm(rho,rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Pterm_grid,interp)
    Knear=interp.Knear;
    d=vecnorm(rho_grid'-rho,2,1)';
    [~,idx]=sort(d,'ascend'); idx=idx(1:min(Knear,numel(idx)));
    dd=d(idx); W=1./(dd.^3+1e-6); W=W/sum(W);

    nx=size(Ad_grid,1); nu=size(Bd_grid,2);
    Ad=zeros(nx); Bd=zeros(nx,nu); xeq=zeros(nx,1); ueq=zeros(nu,1); Pterm=zeros(nx);

    for k=1:numel(idx)
        i=idx(k); w=W(k);
        Ad=Ad+w*Ad_grid(:,:,i);
        Bd=Bd+w*Bd_grid(:,:,i);
        xeq=xeq+w*Xeq_grid(:,i);
        ueq=ueq+w*Ueq_grid(:,i);
        Pterm=Pterm+w*Pterm_grid(:,:,i);
    end
end

%% =========================================================================
% FAST MPC
% =========================================================================

function [tau,DU_prev_out,hit,ok]=lpv_mpc_control_fast(k_sim,x,DU_prev,Ad,Bd,xeq,ueq,P,mpc,Qx,Ru,Pterm,pref_tab,vref_tab)
    nx=14; nu=4; N=mpc.N;

    persistent Rbar D Aineq Qblk cacheN cacheQ cacheR
    if isempty(Rbar) || ~isequal(cacheN,N) || ~isequal(cacheQ,Qx) || ~isequal(cacheR,Ru)
        cacheN=N; cacheQ=Qx; cacheR=Ru;
        Rbar=kron(eye(N),Ru);
        D=diff_matrix(N,nu);
        Aineq=[D; -D];
        Qblk=kron(eye(N),Qx);
    end

    idx0=k_sim; Nt=size(pref_tab,2);

    Xr=zeros(nx,N+1);
    for j=0:N
        idx=idx0+j; if idx>Nt, idx=Nt; end
        p_r=pref_tab(:,idx); v_r=vref_tab(:,idx);
        xref=[p_r; zeros(4,1); v_r; zeros(4,1)];
        Xr(:,j+1)=xref-xeq;
    end
    Xr_stack=Xr(:);
    dx0=x-xeq;

    Qbar=blkdiag(Qblk,Pterm);
    [Sx,Su]=pred_mats(Ad,Bd,N);
    H=Su'*Qbar*Su + Rbar;
    f=Su'*Qbar*(Sx*dx0 - Xr_stack);

    du_lb=(P.tau_min*ones(nu,1) - ueq);
    du_ub=(P.tau_max*ones(nu,1) - ueq);
    lb=repmat(du_lb,N,1);
    ub=repmat(du_ub,N,1);

    A=[]; b=[];
    if mpc.use_rate_constraints
        du_max=mpc.du_max;
        d0=zeros(N*nu,1); d0(1:nu)=DU_prev(1:nu);
        A=Aineq;
        b=[du_max*ones(N*nu,1)+d0; du_max*ones(N*nu,1)-d0];
    end

    if isempty(DU_prev) || numel(DU_prev)~=N*nu
        DU_init=zeros(N*nu,1);
    else
        DU_init=[DU_prev(nu+1:end); DU_prev(end-nu+1:end)];
    end

    Hs=(H+H')/2;
    [DU_star,~,ef]=quadprog(Hs,f,A,b,[],[],lb,ub,DU_init,mpc.qp_opts);

    ok = (ef > 0) && all(isfinite(DU_star));

    if ~ok
        try
            K=dlqr(Ad,Bd,Qx,Ru);
            du0=-K*(dx0 - Xr(:,1));
        catch
            du0=zeros(nu,1);
        end
        DU_prev_out=DU_init;
    else
        du0=DU_star(1:nu);
        DU_prev_out=DU_star;
    end

    tau=ueq+du0;
    epsb=1e-5;
    hit = any(tau <= P.tau_min+epsb) || any(tau >= P.tau_max-epsb);
end

function [Sx,Su]=pred_mats(Ad,Bd,N)
    nx=size(Ad,1); nu=size(Bd,2);
    Sx=zeros((N+1)*nx,nx);
    Su=zeros((N+1)*nx,N*nu);
    for i=0:N
        Ai=Ad^i;
        Sx(i*nx+1:(i+1)*nx,:)=Ai;
        for j=0:N-1
            if j<=i-1
                Aij=Ad^(i-1-j);
                Su(i*nx+1:(i+1)*nx,j*nu+1:(j+1)*nu)=Aij*Bd;
            end
        end
    end
end

function D=diff_matrix(N,nu)
    I=eye(nu);
    D=zeros(N*nu,N*nu);
    D(1:nu,1:nu)=I;
    for k=2:N
        rows=(k-1)*nu+1:k*nu;
        cols=(k-1)*nu+1:k*nu;
        colsm1=(k-2)*nu+1:(k-1)*nu;
        D(rows,cols)=I;
        D(rows,colsm1)=-I;
    end
end

%% =========================================================================
% TRIM + DISCRETIZATION + PLANT + METRICS
% =========================================================================

function [Ad,Bd]=c2d_exact_zoh(A,B,Ts)
    nx=size(A,1); nu=size(B,2);
    M=[A,B; zeros(nu,nx), zeros(nu,nu)];
    Md=expm(M*Ts);
    Ad=Md(1:nx,1:nx);
    Bd=Md(1:nx,nx+1:nx+nu);
end

function xnext=rk4_step(f,t,x,h)
    k1=f(t,x);
    k2=f(t+h/2,x+h*k1/2);
    k3=f(t+h/2,x+h*k2/2);
    k4=f(t+h,x+h*k3);
    xnext=x+(h/6)*(k1+2*k2+2*k3+k4);
end

function dX=plant_dynamics(~,X,tau,P)
    q=X(1:7); dq=X(8:14);
    [M,C,G,B]=nonlinear_matrices(q,dq,P);

    rhs = B*tau - C - G;
    if rcond(M) < 1e-10
        M = M + 1e-8*eye(7,'like',M);
    end
    ddq = M\rhs;

    ddq(6)=ddq(6) - P.cu*dq(6);
    ddq(7)=ddq(7) - P.cv*dq(7);
    dX=[dq; ddq];
end

function metrics=compute_metrics_mpc(t,XM,UM,TM,R,actM,mpc_timing)
    dt=t(2)-t(1);
    e_xyz = XM(:,1:3)-R;
    e_norm = sqrt(sum(e_xyz.^2,2));

    rms_xyz = sqrt(mean(e_xyz.^2,1));
    peak_xyz = max(abs(e_xyz),[],1);

    rms_enorm  = sqrt(mean(e_norm.^2));
    peak_enorm = max(abs(e_norm));

    angM=XM(:,4:5);
    ang_rmsM=sqrt(mean(angM.^2,1));
    ang_peakM=max(abs(angM),[],1);

    ballM=XM(:,6:7);
    ball_rmsM=sqrt(mean(ballM.^2,1));
    ball_peakM=max(abs(ballM),[],1);

    JuM=sum(sum(UM.^2,2))*dt;
    umaxM=max(abs(UM),[],'all');

    Trms = sqrt(mean(TM.^2,1));
    Tpeak = max(TM,[],1);
    Tmin  = min(TM,[],1);

    row={
        'Pos RMS x,y,z [m]',        sprintf('[%.4f %.4f %.4f]',rms_xyz);
        'Pos Peak x,y,z [m]',       sprintf('[%.4f %.4f %.4f]',peak_xyz);
        'Pos error RMS ||e_{xyz}|| [m]',  sprintf('%.4f',rms_enorm);
        'Pos error Peak ||e_{xyz}|| [m]', sprintf('%.4f',peak_enorm);
        'Ang RMS phi,psi [rad]',    sprintf('[%.4f %.4f]',ang_rmsM);
        'Ang Peak phi,psi [rad]',   sprintf('[%.4f %.4f]',ang_peakM);
        'Ball RMS u,v [m]',         sprintf('[%.4f %.4f]',ball_rmsM);
        'Ball Peak u,v [m]',        sprintf('[%.4f %.4f]',ball_peakM);
        'Tension RMS T1..T4 [N]',   sprintf('[%.4f %.4f %.4f %.4f]',Trms);
        'Tension Peak T1..T4 [N]',  sprintf('[%.4f %.4f %.4f %.4f]',Tpeak);
        'Tension Min T1..T4 [N]',   sprintf('[%.4f %.4f %.4f %.4f]',Tmin);
        'Control effort $\int\|\tau\|^2 dt$', sprintf('%.4f',JuM);
        'Max $|\tau|$ [Nm]',        sprintf('%.4f',umaxM);
        'Active-bound count',       sprintf('%d',actM);
        'MPC avg solve time [ms]',  sprintf('%.3f',1e3*mpc_timing.avg_time_s);
        'MPC max solve time [ms]',  sprintf('%.3f',1e3*mpc_timing.max_time_s);
        'MPC success rate [%]',    sprintf('%.2f',mpc_timing.success_rate_pct);
    };

    metrics.table=cell2table(row,'VariableNames',{'Metric','LPV_MPC'});
end

function disp_mpc_run_summary(out,scen)
    fprintf('\n============================================================\n');
    fprintf('%s\n', scen.name);
    fprintf('MPC timing / solver summary\n');
    fprintf('------------------------------------------------------------\n');
    fprintf('Solver                 : %s\n', out.mpc_info.solver);
    fprintf('Algorithm              : %s\n', out.mpc_info.algorithm);
    fprintf('Hardware               : %s\n', out.mpc_info.hardware);
    fprintf('Prediction horizon N   : %d steps\n', out.mpc_info.horizon_steps);
    fprintf('Horizon length         : %.4f s\n', out.mpc_info.horizon_time_s);
    fprintf('Sampling time          : %.4f s\n', out.mpc_info.sample_time_s);
    fprintf('State dimension nx     : %d\n', out.mpc_info.nx);
    fprintf('Input dimension nu     : %d\n', out.mpc_info.nu);
    fprintf('Rate constraints       : %d\n', out.mpc_info.rate_constraints);
    fprintf('du_max                 : %.4f\n', out.mpc_info.du_max);
    fprintf('Max iterations         : %d\n', out.mpc_info.max_iterations);
    fprintf('Optimality tolerance   : %.3e\n', out.mpc_info.optimality_tolerance);
    fprintf('Average solve time     : %.6f s (%.3f ms)\n', out.mpc_timing.avg_time_s, 1e3*out.mpc_timing.avg_time_s);
    fprintf('Maximum solve time     : %.6f s (%.3f ms)\n', out.mpc_timing.max_time_s, 1e3*out.mpc_timing.max_time_s);
    fprintf('Minimum solve time     : %.6f s (%.3f ms)\n', out.mpc_timing.min_time_s, 1e3*out.mpc_timing.min_time_s);
    fprintf('Success rate           : %.2f %%  (%d / %d)\n', out.mpc_timing.success_rate_pct, out.mpc_timing.num_success, out.mpc_timing.num_calls);
    fprintf('============================================================\n\n');
end

%% =========================================================================
% NONLINEAR MODEL
% =========================================================================

function [M,C,G,B]=nonlinear_matrices(q,dq,P)
    x=q(1); y=q(2); z=q(3); phi=q(4); psi=q(5); u=q(6); v=q(7);
    dpsi=dq(5); du=dq(6);

    s_phi=sin(phi); c_phi=cos(phi); s_psi=sin(psi); c_psi=cos(psi);
    proto = q(1) + dq(1);

    M=zeros(7,7,'like',proto);
    C=zeros(7,1,'like',proto);
    G=zeros(7,1,'like',proto);
    B=zeros(7,4,'like',proto);

    M(1,1)=P.M+P.mb;
    M(1,5)=(P.M*P.lG+P.mb*P.lCR)*c_psi - P.mb*u*s_psi; M(5,1)=M(1,5);
    M(1,6)=P.mb*c_psi; M(6,1)=M(1,6);

    M(2,2)=P.M+P.mb;
    M(2,4)=-(P.M*P.lG+P.mb*P.lCR)*c_phi*c_psi + P.mb*u*c_phi*s_psi - P.mb*v*s_phi; M(4,2)=M(2,4);
    M(2,5)=(P.M*P.lG+P.mb*P.lCR)*s_phi*s_psi + P.mb*u*s_phi*c_psi; M(5,2)=M(2,5);
    M(2,6)=P.mb*s_phi*s_psi; M(6,2)=M(2,6);
    M(2,7)=P.mb*c_phi; M(7,2)=M(2,7);

    M(3,3)=P.M+P.mb;
    M(3,4)=-(P.M*P.lG+P.mb*P.lCR)*s_phi*c_psi + P.mb*u*s_phi*s_psi + P.mb*v*c_phi; M(4,3)=M(3,4);
    M(3,5)=-(P.M*P.lG+P.mb*P.lCR)*c_phi*s_psi - P.mb*u*c_phi*c_psi; M(5,3)=M(3,5);
    M(3,6)=-P.mb*c_phi*s_psi; M(6,3)=M(3,6);
    M(3,7)=P.mb*s_phi; M(7,3)=M(3,7);

    M(4,4)=(P.M*P.lG^2 + P.mb*P.lCR^2 + P.Ix)*c_psi^2 + (P.Iz + P.mb*u^2)*s_psi^2 + P.mb*(v^2 - P.lCR*u*sin(2*psi));
    M(4,5)=-P.mb*(u*v*c_psi + v*P.lCR*s_psi); M(5,4)=M(4,5);
    M(4,6)=-P.mb*v*s_psi; M(6,4)=M(4,6);
    M(4,7)=P.mb*(u*s_psi - P.lCR*c_psi); M(7,4)=M(4,7);

    M(5,5)=P.M*P.lG^2 + P.Iy + P.mb*(u^2 + P.lCR^2);
    M(5,6)=P.mb*P.lCR; M(6,5)=M(5,6);

    M(6,6)=P.mb + (P.Ib/P.R^2);
    M(7,7)=P.mb + (P.Ib/P.R^2);

  
    dphi = dq(4);
    dpsi = dq(5);
    du   = dq(6);
    dv   = dq(7);

    C(1) = -((P.M*P.lG + P.mb*P.lCR)*s_psi + P.mb*u*c_psi)*dpsi^2 ...
           - 2*P.mb*s_psi*du*dpsi;

    C(2) = ((P.M*P.lG + P.mb*P.lCR)*s_phi*c_psi - P.mb*v*c_phi)*dphi^2 ...
         + ((P.M*P.lG + P.mb*P.lCR)*s_phi*c_psi - P.mb*u*s_phi*s_psi)*dpsi^2 ...
         + (2*(P.M*P.lG + P.mb*P.lCR)*c_phi*s_psi + 2*P.mb*u*c_phi*c_psi)*dphi*dpsi ...
         + (2*P.mb*c_phi*s_psi)*du*dphi ...
         + (2*P.mb*s_phi*c_psi)*du*dpsi ...
         - (2*P.mb*s_phi)*dv*dphi;

    C(3) = -((P.M*P.lG + P.mb*P.lCR)*c_phi*c_psi - P.mb*u*c_phi*s_psi + P.mb*v*s_phi)*dphi^2 ...
         + ((P.M*P.lG - P.mb*P.lCR)*c_phi*c_psi + P.mb*u*c_phi*s_psi)*dpsi^2 ...
         + (2*(P.M*P.lG + P.mb*P.lCR)*s_phi*s_psi + 2*P.mb*u*s_phi*c_psi)*dphi*dpsi ...
         + (2*P.mb*s_phi*s_psi)*du*dphi ...
         - (2*P.mb*c_phi*c_psi)*du*dpsi ...
         + (2*P.mb*c_phi)*dv*dphi;

    C(4) = (P.mb*(u*v*s_psi - v*P.lCR*c_psi))*dpsi^2 ...
         + ((P.mb*(u^2 - P.lCR^2) - P.M*P.lG^2 - P.Ix + P.Iz)*sin(2*psi) ...
            - 2*P.mb*u*P.lCR*cos(2*psi))*dphi*dpsi ...
         + (2*P.mb*s_psi*(u*s_psi - P.lCR*c_psi))*du*dphi ...
         - (2*P.mb*v*c_psi)*du*dpsi ...
         + (2*P.mb*v)*dv*dphi;

    C(5) = ((P.M*P.lG^2 + P.mb*P.lCR^2 - P.mb*u^2 + P.Ix - P.Iz)*s_psi*c_psi ...
            + P.mb*P.lCR*u*cos(2*psi))*dphi^2 ...
         + (2*P.mb*u)*du*dpsi ...
         - (2*P.mb*(u*c_psi + P.lCR*s_psi))*dv*dphi;

    C(6) = (P.mb*(-u*s_psi + P.lCR*c_psi)*s_psi)*dphi^2 ...
         - (P.mb*u)*dpsi^2 ...
         - (2*P.mb*s_psi)*dv*dphi;

    C(7) = -(P.mb*v)*dphi^2 ...
         + (2*P.mb*(u*c_psi + P.lCR*s_psi))*dphi*dpsi ...
         + (2*P.mb*s_psi)*du*dphi;

    G(3)=(P.M+P.mb)*P.g;
    
    G(4)=-(P.mb*P.lCR + P.M*P.lG)*P.g*s_phi*c_psi + P.mb*P.g*(u*s_phi*s_psi + v*c_phi);
    
    G(5)=-(P.M*P.lG+P.mb*P.lCR)*P.g*c_phi*s_psi - P.mb*P.g*u*c_phi*c_psi;
    
    G(6)=-P.mb*P.g*c_phi*s_psi;
    G(7)=P.mb*P.g*s_phi;

    l1=sqrt(x^2+y^2+(z-P.h)^2);
    l2=sqrt((x-P.a)^2+y^2+(z-P.h)^2);
    l3=sqrt((x-P.a)^2+(y-P.b)^2+(z-P.h)^2);
    l4=sqrt(x^2+(y-P.b)^2+(z-P.h)^2);

    B(1,1)=-x/(P.r*l1);         B(1,2)=-(x-P.a)/(P.r*l2);
    B(1,3)=-(x-P.a)/(P.r*l3);   B(1,4)=-x/(P.r*l4);

    B(2,1)=-y/(P.r*l1);         B(2,2)=-y/(P.r*l2);
    B(2,3)=-(y-P.b)/(P.r*l3);   B(2,4)=-(y-P.b)/(P.r*l4);

    B(3,1)=-(z-P.h)/(P.r*l1);   B(3,2)=-(z-P.h)/(P.r*l2);
    B(3,3)=-(z-P.h)/(P.r*l3);   B(3,4)=-(z-P.h)/(P.r*l4);
end

function [Ad,Bd,xeq,ueq,Kaug]=interp_scheduled_all_aug(rho,rho_grid,Ad_grid,Bd_grid,Xeq_grid,Ueq_grid,Kaug_grid,interp)
    Knear=interp.Knear;
    d=vecnorm(rho_grid'-rho,2,1)';
    [~,idx]=sort(d,'ascend'); idx=idx(1:min(Knear,numel(idx)));
    dd=d(idx); W=1./(dd.^3+1e-6); W=W/sum(W);

    nx=size(Ad_grid,1); nu=size(Bd_grid,2); nx_aug=size(Kaug_grid,2);
    Ad=zeros(nx); Bd=zeros(nx,nu); xeq=zeros(nx,1); ueq=zeros(nu,1); Kaug=zeros(nu,nx_aug);

    for k=1:numel(idx)
        i=idx(k); w=W(k);
        Ad=Ad+w*Ad_grid(:,:,i);
        Bd=Bd+w*Bd_grid(:,:,i);
        xeq=xeq+w*Xeq_grid(:,i);
        ueq=ueq+w*Ueq_grid(:,i);
        Kaug=Kaug+w*Kaug_grid(:,:,i);
    end
end

%% =========================================================================
% TRIM + DISCRETIZATION + PLANT + METRICS
% =========================================================================

function metrics=compute_metrics_lqi(t,XL,UL,R,satL)
    dt=t(2)-t(1);
    eL=XL(:,1:3)-R;

    rmsL=sqrt(mean(eL.^2,1));
    peakL=max(abs(eL),[],1);

    angL=XL(:,4:5);
    ang_rmsL=sqrt(mean(angL.^2,1));
    ang_peakL=max(abs(angL),[],1);

    ballL=XL(:,6:7);
    ball_rmsL=sqrt(mean(ballL.^2,1));
    ball_peakL=max(abs(ballL),[],1);

    JuL=sum(sum(UL.^2,2))*dt;
    umaxL=max(abs(UL),[],'all');

    row={
        'Pos RMS x,y,z [m]', sprintf('[%.4f %.4f %.4f]',rmsL);
        'Pos Peak x,y,z [m]', sprintf('[%.4f %.4f %.4f]',peakL);
        'Ang RMS phi,psi [rad]', sprintf('[%.4f %.4f]',ang_rmsL);
        'Ang Peak phi,psi [rad]', sprintf('[%.4f %.4f]',ang_peakL);
        'Ball RMS u,v [m]', sprintf('[%.4f %.4f]',ball_rmsL);
        'Ball Peak u,v [m]', sprintf('[%.4f %.4f]',ball_peakL);
        'Control effort $\int\|\tau\|^2 dt$', sprintf('%.4f',JuL);
        'Max $|\tau|$ [Nm]', sprintf('%.4f',umaxL);
        'Saturation count', sprintf('%d',satL);
    };
    metrics.table=cell2table(row,'VariableNames',{'Metric','GS_LQI'});
end

%% =========================================================================
% NONLINEAR MODEL
% =========================================================================

function plot_3d_control_fig_lqi(out,P,scen,STYLE)
    X=out.X_LQI; U=out.U_LQI; R=out.R_out;
    tau_mag=vecnorm(U,2,2);
    c=(tau_mag-min(tau_mag))./(max(tau_mag)-min(tau_mag)+1e-9);
    sat_idx=any(abs(U) >= (P.tau_max-1e-5),2);

    figure('Name',[scen.name ' - 3D control effort'],'Position',[120,80,980,760]);
    hold on; grid on; box on;

    plot3(R(:,1),R(:,2),R(:,3),'k--','LineWidth',2.0);
    scatter3(X(:,1),X(:,2),X(:,3),24,c,'filled');

    if any(sat_idx)
        plot3(X(sat_idx,1),X(sat_idx,2),X(sat_idx,3),'ro','MarkerSize',5,'LineWidth',1.2);
    end

    draw_workspace_box(P);
    colormap(jet);
    cb = colorbar;
    cb.Label.String = 'Normalized control effort ||tau||_2';
    cb.Label.Interpreter = 'none';
    cb.FontSize = STYLE.LABEL_FS;

    xlabel('$x$ [m]','FontSize',STYLE.LABEL_FS);
    ylabel('$y$ [m]','FontSize',STYLE.LABEL_FS);
    zlabel('$z$ [m]','FontSize',STYLE.LABEL_FS);
    title('\textbf{3D trajectory with control intensity}','FontSize',STYLE.TITLE_FS);
    axis equal; view(35,25);

    ax=gca; ax.LineWidth=STYLE.AXES_LW; ax.FontSize=STYLE.LABEL_FS;
    if any(sat_idx)
        legend({'Reference','GS-LQI (colored)','Saturation'},'Interpreter','latex','FontSize',STYLE.LEGEND_FS,'Location','best');
    else
        legend({'Reference','GS-LQI (colored)'},'Interpreter','latex','FontSize',STYLE.LEGEND_FS,'Location','best');
    end
end

function C=metrics_common(sim,X,U,Ua,R,P,online)
% Original Table 3 definitions, applied identically to both controllers.
% Original sample sum includes the endpoint (preserved for comparability).
% Additional interval integral excludes the final, unapplied control sample.
e=X(:,1:3)-R; en=vecnorm(e,2,2); ang=X(:,4:5); ball=X(:,6:7); T=U/P.r;
rmsf=@(a)sqrt(mean(a.^2,1)); pk=@(a)max(abs(a),[],1);
vec=@(a)sprintf('[%s]',strtrim(sprintf('%.4f ',a))); num=@(a)sprintf('%.4f',a);
% Same bound contact definition for both, separate from LQI clipping count.
hit=any(U<=P.tau_min+1e-5 | U>=P.tau_max-1e-5,2);
Ta=Ua(1:end-1,:)/P.r;
s=sort(online(:)); pct=@(a)s(max(1,ceil(a*numel(s))));
row={ 'Pos RMS x,y,z [m]',vec(rmsf(e));
 'Pos Peak x,y,z [m]',vec(pk(e));
 'Pos error RMS norm [m]',num(rmsf(en));
 'Pos error Peak norm [m]',num(pk(en));
 'Ang RMS phi,psi [rad]',vec(rmsf(ang));
 'Ang Peak phi,psi [rad]',vec(pk(ang));
 'Ball RMS u,v [m]',vec(rmsf(ball));
 'Ball Peak u,v [m]',vec(pk(ball));
 'Tension RMS T1..T4 [N]',vec(rmsf(T));
 'Tension Peak T1..T4 [N]',vec(max(T,[],1));
 'Tension Min T1..T4 [N]',vec(min(T,[],1));
 'Control effort (legacy sample sum)',num(sim.Ts*sum(U(:).^2));
 'Max abs torque [Nm]',num(max(abs(U(:))));
 'Active-bound count',sprintf('%d',sum(hit));
 'Control effort (applied intervals, commanded)',num(sim.Ts*sum(sum(U(1:end-1,:).^2)));
 'Applied tension min incl disturbance [N]',vec(min(Ta,[],1));
 'Applied tension max incl disturbance [N]',vec(max(Ta,[],1));
 'Applied torque bound violations (intervals)',sprintf('%d',sum(any(Ua(1:end-1,:)<P.tau_min-1e-8 | Ua(1:end-1,:)>P.tau_max+1e-8,2)));
 'Online mean [ms]',num(1000*mean(s));
 'Online max [ms]',num(1000*max(s));
 'Online min [ms]',num(1000*min(s));
 'Online median [ms]',num(1000*median(s));
 'Online P95 [ms]',num(1000*pct(.95));
 'Online P99 [ms]',num(1000*pct(.99));
 'Online deadline misses [%]',num(100*mean(s>sim.Ts));
 'All samples finite',sprintf('%d',all(isfinite(X(:))) && all(isfinite(U(:))))};
C=cell2table(row,'VariableNames',{'Metric','Value'});
end

function plot_comparison(sim,M,L,scen,S)
% Same four-panel arrangement and physical units as manuscript Figs. 3--6.
figure('Name',scen.name,'Position',[80 80 1400 920],'Color','w');
lay=tiledlayout(2,2,'TileSpacing','compact','Padding','compact');
t=sim.tspan; X=M.X_MPC; Y=L.X_LQI;
nexttile; pair_panel(t,X(:,1:3),Y(:,1:3),{'x','y','z'},[1 0 0;0 .65 0;0 0 1],S,M.R_out);
title('\textbf{Position} $(x,y,z)$','FontSize',S.TITLE_FS); ylabel('Position [m]');
nexttile; pair_panel(t,rad2deg(X(:,4:5)),rad2deg(Y(:,4:5)),{'\phi','\psi'},[1 0 0;0 0 1],S,[]);
title('\textbf{Angles} $(\phi,\psi)$','FontSize',S.TITLE_FS); ylabel('Angle [deg]');
nexttile; pair_panel(t,100*X(:,6:7),100*Y(:,6:7),{'u','v'},[1 0 0;0 0 1],S,[]);
title('\textbf{Ball} $(u,v)$','FontSize',S.TITLE_FS); ylabel('Position [cm]'); xlabel('Time [s]');
nexttile; pair_panel(t,M.U_MPC,L.U_LQI,{'\tau_1','\tau_2','\tau_3','\tau_4'},torque_colors(),S,[]);
title('\textbf{Torques} $(\tau)$','FontSize',S.TITLE_FS); ylabel('Torque [Nm]'); xlabel('Time [s]');
controller_footer(lay,S,true);
end

function pair_panel(t,A,B,names,colors,S,R)
% Consistent variable colors, solid MPC and dashed GS-LQI, dotted reference.
hold on; box on; grid on;
h=gobjects(1,size(A,2));
for j=1:size(A,2)
    if ~isempty(R), plot(t,R(:,j),':','Color',colors(j,:)*.55,'LineWidth',1.2,'HandleVisibility','off'); end
    h(j)=plot(t,A(:,j),'-','Color',colors(j,:),'LineWidth',S.LINE_LW);
    plot(t,B(:,j),'--','Color',colors(j,:),'LineWidth',S.LINE_LW,'HandleVisibility','off');
end
labels=cellfun(@(v)['$' v '$'],names,'UniformOutput',false);
xlim([t(1),t(end)]); style_axes(S);
set(gca,'GridAlpha',0.15,'Color','w');
lg=legend(h,labels,'Location','best','FontSize',S.LEGEND_FS,'Box','off');
lg.AutoUpdate='off';
end

function controller_footer(lay,S,has_reference)
% Reserve footer space using the tiled-layout shared xlabel (R2019b).
% Actual line samples occupy the reserved strip below the panel x-labels.
xlabel(lay,' ','FontSize',S.TITLE_FS+10);
f=ancestor(lay,'figure');
oldax=get(f,'CurrentAxes');
ax=axes('Parent',f,'Units','normalized','Position',[.18 .008 .64 .035],...
    'Visible','off','XLim',[0 1],'YLim',[0 1],'Color','none');
hold(ax,'on');
if has_reference, starts=[.02 .36 .69]; else, starts=[.18 .57]; end
styles={'-','--',':'}; labels={'LPV-MPC','GS-LQI','Reference'};
for j=1:numel(starts)
    x=starts(j);
    plot(ax,[x x+.09],[.5 .5],'k','LineStyle',styles{j},'LineWidth',S.LINE_LW,'Clipping','off');
    text(ax,x+.11,.5,labels{j},'FontSize',S.LEGEND_FS,'Interpreter','latex','VerticalAlignment','middle');
end
if isgraphics(oldax), set(f,'CurrentAxes',oldax); end
end

function C=torque_colors()
C=[0 .447 .741; .85 .325 .098; .929 .694 .125; .494 .184 .556];
end

function tension_panel(sim,M,L,scen,S)
% Commanded tensions; disturbance-inclusive extrema are reported separately.
Pcolors=torque_colors();
pair_panel(sim.tspan,M.T_MPC,L.T_LQI,{'T_1','T_2','T_3','T_4'},Pcolors,S,[]);
title(['\textbf{' strrep(scen.name,'+','and') '}'],'Interpreter','latex','FontSize',S.TITLE_FS); xlabel('Time [s]'); ylabel('Tension [N]');
end

function [out,ok]=prepare_output_dir(requested)
% Try the script-relative folder, then a unique temporary folder if denied.
candidates={requested, [tempname(tempdir) '_QuadCable_Results']};
out=requested; ok=false;
for j=1:numel(candidates)
    out=candidates{j};
    try
        if ~exist(out,'dir')
            [made,msg]=mkdir(out);
            if ~made, error('QuadCable:ExportFolder','%s',msg); end
        end
        probe=tempname(out); [fid,msg]=fopen(probe,'w');
        if fid<0, error('QuadCable:ExportFolder','%s',msg); end
        fclose(fid); delete(probe);
        ok=true; fprintf('Export directory: %s\n',out); return;
    catch ME
        warning('QuadCable:ExportFolder','Cannot write to %s: %s',out,ME.message);
    end
end
warning('QuadCable:ExportDisabled','No writable output directory. Results remain in ALL and ALL_METRICS.');
end

function export_current(RUN,name)
% EPS Level 2 color vector output for LaTeX; optional editable FIG retained.
% Each operation is isolated so a FIG error cannot prevent EPS export.
if ~RUN.export, return; end
f=gcf; set(f,'PaperPositionMode','auto','Color','w'); drawnow;
base=fullfile(RUN.output_dir,name);
try
    print(f,[base '.eps'],'-depsc2','-painters');
    fprintf('Saved EPS: %s.eps\n',base);
catch ME
    warning('QuadCable:ExportFailed','EPS export failed: %s',ME.message);
end
try
    savefig(f,[base '.fig']);
catch ME
    warning('QuadCable:ExportFailed','FIG export failed: %s',ME.message);
end
end
