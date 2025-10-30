% Finite-horizon estimation compared to clearvoyant reference
% System: continuously stirred tank reactor (CSTR)

clear; clc; close all
import casadi.*

%% Settings

% Simulation runs
NSIM = 110;

% General
save_data = true; % save simulation data
plot_turnpike = false; % build turnpike figure
plot_system = false; % plot system trajectories
print_figures = false; % print figures to pdf
%PATH_FIGURES = '../../paper/plots/';
PATH_FIGURES = 'plots/';

if plot_turnpike
    rng(12345) % fixed seed for reproducable turnpike figure
    NSIM = 1; % only one simulation run
end

% system dimensions
p.n = 3; % x
p.m = 2; % u
p.q = 3; % w
p.p = 1; % y

% cost function
N=10;
d1 = 1; % dMHE with delay=d1
d2 = 2; % dMHE with delay=d2
cost.P =  eye(p.n)*1e-1;
cost.Q = diag([1e3,1e1,1e5]);
cost.R = eye(p.p)*10;
cost.G = cost.R;
constant_P = false;

% additional settings for figs
height = 6;
width = 9;
fontsize = 9;
lscale = 170;
lblue = [lscale,lscale,255]/255;
lblack = [lscale,lscale,lscale]/255;
lred = [255,lscale,lscale]/255;
lmag = [255,lscale,255]/255;
lcyan = [lscale,255,255]/255;
llscale = 200;
llblue = [llscale,llscale,255]/255;
llblack = [llscale,llscale,llscale]/255;
llred = [255,llscale,llscale]/255;

%% Settings

% parameters
p.k.F0 = 0.1;
p.k.T0 = 350;
p.k.c0 = 1;
p.k.r = 0.219;
p.k.k0 = 7.2e10;
p.k.EoR = 8750;
p.k.U = 54.94;
p.k.rho = 1000;
p.k.Cp = 0.239;
p.k.dH = -5e4;

% CT dynamics
% x = [c,T,h] u=[Tc;F]
p.f_ct = @(x,u) [ ...
    p.k.F0*(p.k.c0-x(1))/pi/p.k.r^2/x(3) ...
    - p.k.k0*x(1)*exp(-p.k.EoR/x(2));...
    p.k.F0*(p.k.T0-x(2))/pi/p.k.r^2/x(3) ...
    - p.k.dH/p.k.rho/p.k.Cp*p.k.k0*x(1)*exp(-p.k.EoR/x(2)) ...
    + 2*p.k.U/p.k.r/p.k.rho/p.k.Cp*(u(1)-x(2));...
    (p.k.F0-u(2))/pi/p.k.r^2;];

% RK4 integrator
p.DT = 0.25;
p.k1 = @(x,u) p.f_ct(x,u);
p.k2 = @(x,u) p.f_ct(x + p.DT/2*p.k1(x,u),u);
p.k3 = @(x,u) p.f_ct(x + p.DT/2*p.k2(x,u),u);
p.k4 = @(x,u) p.f_ct(x + p.DT*p.k3(x,u),u);
p.f_rk = @(x,u) x+p.DT/6*(p.k1(x,u)+2*p.k2(x,u)+2*p.k3(x,u)+p.k4(x,u));

% DT model with process disturbance
p.f = @(x,u,w) p.f_rk(x,u) + w;
p.h = @(x,u,v) x(2) + v;

% jacobians
p.Afun = get_jacobian(p);
p.C = [0 1 0];

% steady-state pair
x_ss = [0.878;324.5;0.659];
u_ss = [300;0.1];

% disturbance bounds
D.w = [-ones(p.q,1) ones(p.q,1)].*[5e-3;1;5e-3];
D.v = [-ones(p.p,1) ones(p.p,1)]*3;

% constraints X, W, V
Z.x = [[0.5,1.2]; [200,400]; [0.5,1.2]];
Z.w = [-inf(p.q,1),inf(p.q,1)];
Z.v = [-inf(p.p,1),inf(p.p,1)];

% initial states
sim_x0 = [0.8;295;0.7]; % true initial state
bar_x0 = Z.x(:,1) + (Z.x(:,2)-Z.x(:,1)).*rand(p.n,1);

% set interval for initial prior for multi simulations (NSIM>1)
DEV = 0.25;
x0_I = [sim_x0 - DEV*sim_x0, sim_x0 + DEV*sim_x0];

% simulation length
T = 200;

% create FIE solver
FIE_solver = NLP.create(T,cost,p);

%% Simulation runs
RES_SSE = nan(NSIM,10);  
for k = 1:NSIM

    disp(['k = ' num2str(k) '/' num2str(NSIM)])

    % sample initial prior estimate
    if ~plot_turnpike
        bar_x0 = x0_I(:,1) + (x0_I(:,2)-x0_I(:,1)).*rand(p.n,1);
    end

    % generate data
    sim_X = zeros(p.n,T+1);
    sim_X(:,1) = sim_x0;
    simulate_system = true;
    while simulate_system
        sim_U = zeros(p.m,T+1);
        sim_Y = zeros(p.p,T+1);

        % uniformly distributed noise
        sim_W = D.w(:,1) + (D.w(:,2)-D.w(:,1)).*rand(p.q,T);
        sim_V = D.v(:,1) + (D.v(:,2)-D.v(:,1)).*rand(p.p,T+1);

        % generate control input
        u_s = 0;
        u_i=1;
        for i = 1:T
        
            if u_i >= 50 & u_i < 100
                u_s = u_s-0.05;
            end

            if u_i >= 150 & u_i < 200
                u_s = u_s+0.05;
            end
            
            if u_i==200
                u_s = 0;
                u_i = 1;
            end
        
            u_delta = [10; 0]*u_s;
            sim_U(:,i) = u_ss + u_delta;
            sim_X(:,i+1) = p.f(sim_X(:,i),sim_U(:,i),sim_W(:,i));
            sim_Y(:,i) = p.h(sim_X(:,i),sim_U(:,i),sim_V(:,i)); 
        
            u_i = u_i+1;
        end
        sim_U(:,T+1) = u_ss + u_delta;
        sim_Y(:,T+1) = p.h(sim_X(:,T+1),sim_U(:,T+1),sim_V(:,T+1));

        simulate_system = false;
        if any(max(sim_X,[],2)>Z.x(:,2))
            warning('sim_X violates upper bound - resample trajectory')
            simulate_system = true;
        end

        if any(min(sim_X,[],2)<Z.x(:,1))
            warning('sim_X violates lower bound - resample trajectory')
            simulate_system = true;
        end
    end

    if plot_system
        figure
        subplot(2,2,1)
        plot(0:T,sim_U(1,:),'m')
        ylabel('reactor cooling T_c')

        subplot(2,2,2)
        plot(0:T,sim_X(1,:),'k')
        ylabel('molar concentration c')

        subplot(2,2,3)
        hold on
        ylabel('reactor temperature T')
        plot(0:T,sim_Y(1,:),'g.')
        plot(0:T,sim_X(2,:),'k')
        hold off

        subplot(2,2,4)
        plot(0:T,sim_X(3,:),'k')
        ylabel('reactor level')
    end
    
    %% FIE solution with full data
    FIE_par.U = sim_U;
    FIE_par.Y = sim_Y;
    FIE_par.Xp = bar_x0;
    FIE_par.Pp = cost.P*0;
    FIE_warmstart.X = repmat(x_ss,1,T+1);
    FIE_warmstart.W = zeros(p.n,T);
    FIE_solution = NLP.solve(FIE_solver,FIE_warmstart,FIE_par,Z);
    FIE_X = FIE_solution.X;
    
    %% MHE
    xp1 = bar_x0;
    xp2 = bar_x0;
    xp3 = bar_x0;
    P1 = inv(cost.P);
    P2 = inv(cost.P);
    P3 = inv(cost.P);
    MHE_X_1 = nan(p.n,T);
    MHE_X_2 = MHE_X_1;
    MHE_X_3_d0 = MHE_X_1;
    MHE_X_3_d1 = MHE_X_1;
    MHE_X_3_d2 = MHE_X_1;
    AE_X = MHE_X_1;
    warmstart_1.X = bar_x0;
    warmstart_1.W = [];
    warmstart_2 = warmstart_1;
    warmstart_3 = warmstart_1;
    
    % FIE loop
    for t = 1:N  % 1 <= t <= N-1
            
        % update priors
        xp2 = warmstart_2.X(:,1);
        
        % create solver
        solver = NLP.create(t-1,cost,p);
    
        % read input-output data
        par.U = sim_U(:,1:t);
        par.Y = sim_Y(:,1:t);
    
        % MH1: filtering prior
        par.Xp = xp1;
        par.Pp = inv(P1);
        solution = NLP.solve(solver,warmstart_1,par,Z);
        MHE_X_1(:,t) = solution.X(:,end);
        warmstart_1 = NLP.init(N,solution,par.U(:,t),p);
    
        % MH2: smoothing prior
        par.Xp = xp2;
        par.Pp = inv(P2);
        solution = NLP.solve(solver,warmstart_2,par,Z);
        MHE_X_2(:,t) = solution.X(:,end);
        warmstart_2 = NLP.init(N,solution,par.U(:,t),p);
    
    
        % MH3: turnpike prior and delta MHE
        par.Xp = xp3;
        par.Pp = inv(P3);
        solution = NLP.solve(solver,warmstart_3,par,Z);
        MHE_X_3_d0(:,t) = solution.X(:,end);
        warmstart_3 = NLP.init(N,solution,par.U(:,t),p);
        if t >= N/2+1
            xp3 = solution.X(:,1);
            AE_X(:,t-N/2) = solution.X(:,t-N/2);
        end
        if t>= d1+1
            MHE_X_3_d1(:,t-d1) = solution.X(:,t-d1);
        end
        if t>= d2+1
            MHE_X_3_d2(:,t-d2) = solution.X(:,t-d2);
        end    
    end
    
    % MHE solver
    solver = NLP.create(N,cost,p);
    
    % figure turnpike
    if plot_turnpike
        close all
        t_star = [150, 170];
        fe = create_fig(fontsize,height,width);
        ylabel('$|\tilde{x}_{j|t}^*-x_j^{\infty}|$', 'FontName', 'Times','FontSize',fontsize)
        hold on
        ple1=[];
        ple2=[];
        ple3=[];
    end
    

    % bounds for prior weighting matrix (if "+-inf" -> not used)
    Pp_bound_max = -inf;
    Pp_bound_min = inf;

    % MHE loop
    for t= N+1:T+1
    
        % prior weightings
        xp1 = MHE_X_1(:,t-N);
        xp2 = warmstart_2.X(:,1);
        xp3 = AE_X(:,t-N);
    
        % read input-output data
        par.U = sim_U(:,t-N:t);
        par.Y = sim_Y(:,t-N:t);
    
        % MH1: filtering prior
        par.Xp = xp1;
        par.Pp = inv(P1);
        Pp_bound_max = max([Pp_bound_max,eig(par.Pp)']);
        Pp_bound_min = min([Pp_bound_min,eig(par.Pp)']);
        solution = NLP.solve(solver,warmstart_1,par,Z);
        MHE_X_1(:,t) = solution.X(:,end);
        warmstart_1 = NLP.init(N,solution,par.U(:,end),p);
        XT1 = solution.X;
    
        % MH2: smoothing prior
        par.Xp = xp2;
        par.Pp = inv(P2);
        Pp_bound_max = max([Pp_bound_max,eig(par.Pp)']);
        Pp_bound_min = min([Pp_bound_min,eig(par.Pp)']);
        solution = NLP.solve(solver,warmstart_2,par,Z);
        MHE_X_2(:,t) = solution.X(:,end);
        warmstart_2 = NLP.init(N,solution,par.U(:,end),p);
        XT2 = solution.X;
    
        % MH3: turnpike prior
        par.Xp = xp3;
        par.Pp = inv(P3);
        Pp_bound_max = max([Pp_bound_max,eig(par.Pp)']);
        Pp_bound_min = min([Pp_bound_min,eig(par.Pp)']);
        solution = NLP.solve(solver,warmstart_3,par,Z);
        MHE_X_3_d0(:,t) = solution.X(:,N+1);
        MHE_X_3_d1(:,t-d1) = solution.X(:,N+1-d1);
        MHE_X_3_d2(:,t-d2) = solution.X(:,N+1-d2);
        AE_X(:,t-N/2) = solution.X(:,N/2+1);
        warmstart_3 = NLP.init(N,solution,par.U(:,end),p);
        XT3 = solution.X;
    
    
        % tunpike figure
        if plot_turnpike
            TT = t-N-1:t-1;
            ET1 = vecnorm(FIE_X(:,t-N:t)-XT1);
            ET2 = vecnorm(FIE_X(:,t-N:t)-XT2);
            ET3 = vecnorm(FIE_X(:,t-N:t)-XT3);
            
            % plot in fig-error states
            if ismembertol(t,t_star)
                ple1 = [ple1, plot(TT,ET1,'-o','LineWidth',1,'Color',[0,0,1])];
                ple2 = [ple2, plot(TT,ET2,'-o','LineWidth',1,'Color',[0,0,0])];
                ple3 = [ple3, plot(TT,ET3,'-o','LineWidth',1,'Color',[1,0,0])];
            else
                plot(TT,ET1,'-','LineWidth',1,'Color',llblue);
                plot(TT,ET2,'-','LineWidth',1,'Color',llblack);
                plot(TT,ET3,'-','LineWidth',1,'Color',llred);
                
            end
        end
    
        % update prior weightings
        if ~constant_P
            P1 = EKF_update(P1,xp1,par.U(:,1),cost,p);
            P2 = EKF_update(P2,xp2,par.U(:,1),cost,p);
            P3 = EKF_update(P3,xp3,par.U(:,1),cost,p);
        end

    end

    %% Extended Kalman filter and fixed-lag RTS smoother
    
    % initial values
    EKF_x0 = bar_x0;
    EKF_P0 = inv(cost.P);
    
    % holders
    EKF_X_pred = nan(p.n,T); % forward prediction estimate
    EKF_P_pred = nan(p.n,p.n,T); % forward prediction covariance
    EKF_X = nan(p.n,T); % forward filtering estimate
    EKF_P = nan(p.n,p.n,T); % forward filtering covariance
    RTS_X_d1 = nan(p.n,T-d1); % final estimate
    RTS_X_AE = nan(p.n,T-N/2); % final estimate

    % initialize EKF
    EKF_X_pred(:,1) = EKF_x0;
    EKF_P_pred(:,:,1) = EKF_P0;
    [EKF_xfk,EKF_Pfk] = RTS.filter(EKF_x0,EKF_P0,sim_Y(:,1),cost,p);
    EKF_X(:,1) = EKF_xfk;
    EKF_P(:,:,1) = EKF_Pfk;
    
    for i = 2:T
    
        % forward propagation
        u = sim_U(:,i-1);
        [EKF_xfk,EKF_Pfk] = RTS.predict(EKF_xfk,EKF_Pfk,u,cost,p);
        EKF_X_pred(:,i) = EKF_xfk;
        EKF_P_pred(:,:,i) = EKF_Pfk;
    
        % forward measurement update
        y = sim_Y(:,i);
        [EKF_xfk,EKF_Pfk] = RTS.filter(EKF_xfk,EKF_Pfk,y,cost,p);
        EKF_X(:,i) = EKF_xfk;
        EKF_P(:,:,i) = EKF_Pfk;
    
        % backward smoothing d1
        RTS_xbk = EKF_X(:,i);
        RTS_Pbk = EKF_P(:,:,i);
        i_lag = max(1,i-d1);
        for j = i-1:-1:i_lag
        
            xf_j = EKF_X(:,j);
            Pf_j = EKF_P(:,:,j);
            xf_pred_jp1 = EKF_X_pred(:,j+1);
            Pf_pred_jp1 = EKF_P_pred(:,:,j+1);
            u = sim_U(:,j);
            [RTS_xbk,RTS_Pbk] = RTS.smooth(RTS_xbk,RTS_Pbk,xf_j,Pf_j,xf_pred_jp1,Pf_pred_jp1,u,p);    
        end
        RTS_X_d1(:,i_lag) = RTS_xbk;

        % backward smoothing AE
        RTS_xbk = EKF_X(:,i);
        RTS_Pbk = EKF_P(:,:,i);
        i_lag = max(1,i-N/2);
        for j = i-1:-1:i_lag
        
            xf_j = EKF_X(:,j);
            Pf_j = EKF_P(:,:,j);
            xf_pred_jp1 = EKF_X_pred(:,j+1);
            Pf_pred_jp1 = EKF_P_pred(:,:,j+1);
            u = sim_U(:,j);
            [RTS_xbk,RTS_Pbk] = RTS.smooth(RTS_xbk,RTS_Pbk,xf_j,Pf_j,xf_pred_jp1,Pf_pred_jp1,u,p);    
        end
        RTS_X_AE(:,i_lag) = RTS_xbk;  
    end
    

    % Post-processing        
    e1 = MHE_X_1(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e2 = MHE_X_2(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e3 = MHE_X_3_d0(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e4 = MHE_X_3_d1(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e5 = MHE_X_3_d2(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e6 = AE_X(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e7 = FIE_X(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e8 = EKF_X(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e9 = RTS_X_d1(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e10 = RTS_X_AE(:,1:T-N/2)-sim_X(:,1:T-N/2);

    RES_SSE(k,1) = sum(vecnorm(e1).^2);
    RES_SSE(k,2) = sum(vecnorm(e2).^2);
    RES_SSE(k,3) = sum(vecnorm(e3).^2);
    RES_SSE(k,4) = sum(vecnorm(e4).^2);
    RES_SSE(k,5) = sum(vecnorm(e5).^2);
    RES_SSE(k,6) = sum(vecnorm(e6).^2);
    RES_SSE(k,7) = sum(vecnorm(e7).^2);
    RES_SSE(k,8) = sum(vecnorm(e8).^2);
    RES_SSE(k,9) = sum(vecnorm(e9).^2);
    RES_SSE(k,10) = sum(vecnorm(e10).^2);

end

RES_SSE_mean = sum(RES_SSE,1)/(NSIM);

%% save data
if save_data
    close all
    clear FIE_solver % to save space
    save('data/CSTR_res.mat')
end

%% Post-processing

% errors wrt infinite horizon estimator
E1 = vecnorm(MHE_X_1(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E2 = vecnorm(MHE_X_2(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E3 = vecnorm(MHE_X_3_d0(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E4 = vecnorm(MHE_X_3_d1(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E5 = vecnorm(MHE_X_3_d2(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E6 = vecnorm(AE_X(:,1:T-N/2)-FIE_X(:,1:T-N/2));

% finish turnpike figure
if plot_turnpike & ~save_data
    hold off
    uistack(ple1,'top')
    uistack(ple2,'top')
    uistack(ple3,'top')

    xlim([130,180])
    ylim([0,0.7])
    set(gca, 'Layer', 'top')
    %legend('filtering','smoothing','turnpike',...
    %'NumColumns',3,'Location','North','Interpreter','tex')

    if print_figures
        name_str = [PATH_FIGURES 'example_MHE_CSTR_TP.pdf'];
        exportgraphics(fe,name_str)
    end
end

%% other figs
Tplot = T-N/2-1;
figure
subplot(3,1,1)
hold on
plot(sim_X(1,:),'m')
plot(MHE_X_1(1,:),'b-.')
plot(MHE_X_2(1,:),'k-.')
plot(MHE_X_3_d0(1,:),'r-.')
plot(AE_X(1,:),'c-.')
plot(FIE_X(1,:),'g-.')
plot(EKF_X(1,:),'--')
plot(RTS_X_d1(1,:),'--')
plot(RTS_X_AE(1,:),'--')
plot([1,T],[Z.x(1,1),Z.x(1,1)],'k--')
plot([1,T],[Z.x(1,2),Z.x(1,2)],'k--')
hold off
legend('true','MHE 1','MHE 2','MHE 3','AE','FIE','EKF','RTS 1','RTS 2','Location','eastoutside')
subplot(3,1,2)
hold on
plot(sim_Y(1,:),'g.')
plot(sim_X(2,:),'m')
plot(T,MHE_X_1(2,:),'b-.')
plot(MHE_X_2(2,:),'k-.')
plot(MHE_X_3_d0(2,:),'r-.')
plot(AE_X(2,:),'c-.')
plot(FIE_X(2,:),'g-.')
plot(EKF_X(2,:),'--')
plot(RTS_X_d1(2,:),'--')
plot(RTS_X_AE(2,:),'--')
plot([1,T],[Z.x(2,1),Z.x(2,1)],'k--')
plot([1,T],[Z.x(2,2),Z.x(2,2)],'k--')
legend('y','true','MHE 1','MHE 2','MHE 3','AE','FIE','EKF','RTS 1','RTS 2','Location','eastoutside')
hold off
subplot(3,1,3)
hold on
plot(sim_X(3,:),'m')
plot(MHE_X_1(3,:),'b-.')
plot(MHE_X_2(3,:),'k-.')
plot(MHE_X_3_d0(3,:),'r-.')
plot(AE_X(3,:),'c-.')
plot(FIE_X(3,:),'g-.')
plot(EKF_X(3,:),'--')
plot(RTS_X_d1(3,:),'--')
plot(RTS_X_AE(3,:),'--')
plot([1,T],[Z.x(3,1),Z.x(3,1)],'k--')
plot([1,T],[Z.x(3,2),Z.x(3,2)],'k--')
hold off
legend('true','MHE 1','MHE 2','MHE 3','AE','FIE','EKF','RTS 1','RTS 2','Location','eastoutside')

%%
fe = create_fig(fontsize,height,width);
ylabel('$|\hat{x}_t-x^{\infty}_t|$', 'FontName', 'Times','FontSize',fontsize)
hold on
Tplot = T-N/2-1;
msize = 10;
scatter(0:Tplot,E1,msize,lblue,'filled');
scatter(0:Tplot,E2,msize,lblack,'filled');
scatter(0:Tplot,E3,msize,lred,'filled');
scatter(0:Tplot,E4,msize,lmag,'filled');
scatter(0:Tplot,E6,msize,lcyan,'filled');
p1 = plot(0:Tplot,movmean(E1,N+1),'b','LineWidth',1.5);
p2 = plot(0:Tplot,movmean(E2,N+1),'-.k','LineWidth',1.5);
p3 = plot(0:Tplot,movmean(E3,N+1),'--r','LineWidth',1.5);
p4 = plot(0:Tplot,movmean(E4,N+1),'m','LineWidth',1.5);
p6 = plot(0:Tplot,movmean(E6,N+1),'c','LineWidth',1.5);
hold off
set(gca, 'YScale', 'log')
ylim([1e-3,1e0])
legend([p1,p2,p3,p4,p6],'filtering','smoothing','turnpike','δMHE, δ=1','δMHE, δ=N/2',...
    'NumColumns',2,'Location','south','FontName','Times','FontSize',fontsize,'Interpreter','tex')
if print_figures
    name_str = [PATH_FIGURES 'example_MHE_CSTR_E.pdf'];
    exportgraphics(fe,name_str)
end


%% helpers
function fun_jac = get_jacobian(p)
    x = casadi.SX.sym('x',p.n,1);
    u = casadi.SX.sym('u',p.m,1);
    f = p.f(x,u,zeros(p.q,1));
    jac_f = jacobian(f,x);
    fun_jac = casadi.Function('jac_f',{x,u},{jac_f});
end

function P = EKF_update(P,X,U,cost,p)

    A = full(p.Afun(X,U));
    C = [0,1,0];
    Q = inv(cost.Q);
    R = inv(cost.R);

    P = A*P*A'+Q;
    K = P*C'/(C*P*C'+R);
    P = (eye(p.n)-K*C)*P;
end

function fig = create_fig(fontsize,height,width)

    fig = figure; 
    
    % Fonts
    set(fig,'DefaultAxesTickLabelInterpreter','latex')
    set(fig,'DefaultLegendInterpreter','latex')
    set(fig,'defaultTextInterpreter','latex')
    fig.Units = 'centimeters';
    grid off
    set(gca,'Color','none','FontName','Times','FontSize',fontsize)
    set(gcf, 'Color', 'w');
    box on

    
    % Dimensions
    xlabel('$t$', 'FontName', 'Times','FontSize',fontsize)
    plotsize = get(fig, 'Position');
    pos = [plotsize(1), plotsize(2), width, height];
    set(fig, 'Position', pos); 
end

