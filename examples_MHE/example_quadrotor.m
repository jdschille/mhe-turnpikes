% Finite-horizon estimation compared to clearvoyant reference
% System: quadrotor

clear; clc; close all
import casadi.*
load data/QUAD_contr_input_seq.mat

%% Settings

% Simulation runs
NSIM = 102;

% General
save_data = false; % save simulation data
plot_turnpike = false; % build turnpike figure
print_figures = false; % print figures to pdf
%PATH_FIGURES = '../../paper/plots/';
PATH_FIGURES = 'plots/';


if plot_turnpike
    rng(12345) % fixed seed for reproducable turnpike figure
    NSIM = 1; % only one simulation run
end


% Data length
T = 1000;
sim_U = sim_U(:,1:T+1);

% system dimensions
p.n = 12; % x
p.m = 4; % u
p.q = 12; % w
p.p = 6; % y

% cost function
N=30;
d1 = 1; % dMHE with delay=d1
d2 = 3; % dMHE with delay=d2
cost.P = eye(p.n)*1e1;
cost.Q = blkdiag(eye(3)*1e2,eye(3)*1e4,eye(3)*1e3,eye(3)*1e5);
cost.R = blkdiag(eye(3)*1e1,eye(3)*1e2);
cost.G = cost.R;
constant_P = false;

%% Parameters
% parameters
p.ms = 1.9;
p.g = 9.8;
p.J = diag([0.0059, 0.0059, 0.0107]);
p.d = 0.25;
p.cT = 1e-5; 
p.cQ = 1e-6;
p.e3 = [0;0;1];
p.a11 = 0.25*p.ms;
p.b12 = 0.6*p.ms;
p.d33 = p.d^2*p.a11;
p.skew = @(a) [0,-a(3),a(2);a(3),0,-a(1);-a(2),a(1),0]; % for cross product
p.B = p.b12*p.skew(p.e3);
p.D = p.d33*(p.e3*p.e3');

% rotation matrix for z,y,x sequence
p.R = @(xi) ...
    [cos(xi(3)),-sin(xi(3)),0;sin(xi(3)),cos(xi(3)),0;0,0,1]...
    *[cos(xi(2)),0,sin(xi(2));0,1,0;-sin(xi(2)),0,cos(xi(2))]...
    *[1,0,0;0,cos(xi(1)),-sin(xi(1));0,sin(xi(1)),cos(xi(1))];

p.Gamma = @(xi) ...
    [1,sin(xi(1))*tan(xi(2)),cos(xi(1))*tan(xi(2));...
    0,cos(xi(1)),-sin(xi(1));...
    0,sin(xi(1))*sec(xi(2)),cos(xi(1))*sec(xi(2))];

p.Tm = [p.cT,p.cT,p.cT,p.cT;...
    0,-p.d*p.cT,0,p.d*p.cT;...
    p.d*p.cT,0,-p.d*p.cT,0;...
    -p.cQ,p.cQ,-p.cQ,p.cQ];
p.Tu = @(u) p.Tm(1,:)*u.^2;
p.tau = @(u) p.Tm(2:end,:)*u;

% CT dynamics
p.f_ct = @(x,u)[...
    x(7:9);...
    p.Gamma(x(4:6))*x(10:12);...
    1/p.ms*(p.ms*p.g*p.e3-p.Tu(u)*p.R(x(4:6))*p.e3-p.R(x(4:6))*p.B*x(10:12));...
    p.J\(-p.skew(x(10:12))*p.J*x(10:12)+p.tau(u)-p.D*x(10:12))];

% RK4 integrator
p.DT = 0.05;
p.f_eu = @(x,u) x+p.DT*p.f_ct(x,u);

% DT model with  disturbance and output
p.f = @(x,u,w) p.f_eu(x,u) + w;
p.C = [eye(p.p) zeros(p.p,p.n-p.p)]; % pos and orientation
p.h = @(x,u,v) p.C*x + v;

% jacobian
p.Afun = get_jacobian(p);

% initial states
sim_x0 = zeros(p.n,1);
x0_I = [-1;-1;-1;-pi/16;-pi/16;-pi/16;zeros(6,1)];

% disturbance bounds
D.w = [-ones(p.q,1) ones(p.q,1)].*[ones(3,1)*2e-2;ones(3,1)*2e-5;ones(3,1)*2e-3;ones(3,1)*2e-6];
D.v = [-ones(p.p,1) ones(p.p,1)].*[ones(3,1)*2e-1;ones(3,1)*5e-2];

% constraints
Z.x = [-inf(p.n,1),inf(p.n,1)];
Z.w = [-inf(p.q,1),inf(p.q,1)]; %D.w;
Z.v = [-inf(p.p,1),inf(p.p,1)]; %D.v

% create FIE solver
disp('Create FIE solver')
FIE_solver = NLP.create(T,cost,p);

%% Simulations
RES_SSE = nan(NSIM,7);
for k = 1:NSIM

    disp(['k = ' num2str(k) '/' num2str(NSIM)])

    % sample prior estimate
    bar_x0 = x0_I + (-x0_I-x0_I).*rand(p.n,1);

    % Simulate system
    sim_X = zeros(p.n,T+1);
    sim_X(:,1) = sim_x0;
    sim_Y = zeros(p.p,T+1);
    
    % disturbance
    sim_W = D.w(:,1) + (D.w(:,2)-D.w(:,1)).*rand(p.q,T);
    sim_V = D.v(:,1) + (D.v(:,2)-D.v(:,1)).*rand(p.p,T+1);
    for i = 1:T
        sim_X(:,i+1) = p.f(sim_X(:,i),sim_U(:,i),sim_W(:,i));
        sim_Y(:,i) = p.h(sim_X(:,i),sim_U(:,i),sim_V(:,i)); 
    end
    sim_Y(:,T+1) = p.h(sim_X(:,T+1),sim_U(:,T+1),sim_V(:,T+1));   
    
    if plot_turnpike
        close all
        figure
        hold on
        plot3(sim_X(1,:),sim_X(2,:),sim_X(3,:),'-r')
        plot3(sim_Y(1,:),sim_Y(2,:),sim_Y(3,:),'.b')
        hold off
    end
    
    %% FIE solution with full data
    FIE_par.U = sim_U;
    FIE_par.Y = sim_Y;
    FIE_par.Xp = bar_x0;
    FIE_par.Pp = cost.P*0;
    FIE_warmstart.X = sim_X;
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
        t_star = round(200:2*N:T-5); %[522,558,593]; %140;
        height = 6.5;
        width = 9.3;
        fontsize = 9;
        fe = create_fig(fontsize,height,width);
        ylabel('$|\hat{x}_{j|t}^*-x^{\infty}_t|$', 'FontName', 'Times','FontSize',fontsize)
        hold on
        ple1=[];
        ple2=[];
        ple3=[];
    end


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
        solution = NLP.solve(solver,warmstart_1,par,Z);
        MHE_X_1(:,t) = solution.X(:,end);
        warmstart_1 = NLP.init(N,solution,par.U(:,end),p);
        XT1 = solution.X;
    
        % MH2: smoothing prior
        par.Xp = xp2;
        par.Pp = inv(P2);
        solution = NLP.solve(solver,warmstart_2,par,Z);
        MHE_X_2(:,t) = solution.X(:,end);
        warmstart_2 = NLP.init(N,solution,par.U(:,end),p);
        XT2 = solution.X;
    
        % MH3: turnpike prior
        par.Xp = xp3;
        par.Pp = inv(P3);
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
                ple3 = [ple3, plot(TT(N/2+1),ET3(N/2+1),'xc','MarkerSize',10)];
                ple1 = [ple1, plot(TT,ET1,'-o','LineWidth',1,'Color',[0,0,1])];
                ple2 = [ple2, plot(TT,ET2,'-o','LineWidth',1,'Color',[0,0,0])];
                ple3 = [ple3, plot(TT,ET3,'-o','LineWidth',1,'Color',[1,0,0])];
                %ple_AE = [TT(N/2+1),ET3(N/2+1)];
            else
                plot(TT,ET1,'-','LineWidth',1,'Color',[225,225,255]/255);
                plot(TT,ET2,'-','LineWidth',1,'Color',[225,225,225]/255);
                plot(TT,ET3,'-','LineWidth',1,'Color',[255,225,225]/255);
                
            end
        end

    
        % update prior weightings
        if ~constant_P
            P1 = EKF_update(P1,xp1,par.U(:,1),cost,p);
            P2 = EKF_update(P2,xp2,par.U(:,1),cost,p);
            P3 = EKF_update(P3,xp3,par.U(:,1),cost,p);
        end
    end
    
    % Post-processing        
    e1 = MHE_X_1(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e2 = MHE_X_2(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e3 = MHE_X_3_d0(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e4 = MHE_X_3_d1(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e5 = MHE_X_3_d2(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e6 = AE_X(:,1:T-N/2)-sim_X(:,1:T-N/2);
    e7 = FIE_X(:,1:T-N/2)-sim_X(:,1:T-N/2);

    RES_SSE(k,1) = sum(vecnorm(e1).^2);
    RES_SSE(k,2) = sum(vecnorm(e2).^2);
    RES_SSE(k,3) = sum(vecnorm(e3).^2);
    RES_SSE(k,4) = sum(vecnorm(e4).^2);
    RES_SSE(k,5) = sum(vecnorm(e5).^2);
    RES_SSE(k,6) = sum(vecnorm(e6).^2);
    RES_SSE(k,7) = sum(vecnorm(e7).^2);
end

RES_SSE_mean = sum(RES_SSE,1)/(NSIM);

%% save data
if save_data
    close all
    clear FIE_solver % to save space
    save('data/QUAD_res.mat')
end

%% post processing

% finish turnpike figure
if plot_turnpike & ~save_data
    %plot(0:T-N/2-1,E4,'om','LineWidth',1);
    %plot(0:T-N/2-1,E4,'ob','LineWidth',1);
    %plot(0:T-N/2-1,E5,'ok','LineWidth',1);
    %plot(0:T-N/2-1,E6,'-oc','LineWidth',1);
    hold off
    uistack(ple1,'top')
    uistack(ple2,'top')
    uistack(ple3,'top')
end

% errors wrt benchmark
E1 = vecnorm(MHE_X_1(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E2 = vecnorm(MHE_X_2(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E3 = vecnorm(MHE_X_3_d0(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E4 = vecnorm(MHE_X_3_d1(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E5 = vecnorm(MHE_X_3_d2(:,1:T-N/2)-FIE_X(:,1:T-N/2));
E6 = vecnorm(AE_X(:,1:T-N/2)-FIE_X(:,1:T-N/2));

% plot errors wrt benchmark
height = 5.5;
width = 9.45;
fontsize = 9;
fe = create_fig(fontsize,height,width);
ylabel('$eee$', 'FontName', 'Times','FontSize',fontsize)
hold on
Tplot = T-N/2-1;
p1 = plot(0:Tplot,E1,'b-.','LineWidth',1);
p2 = plot(0:Tplot,E2,'k-.','LineWidth',1);
p3 = plot(0:Tplot,E3,'r-.','LineWidth',1);
p4 = plot(0:Tplot,E4,'g-','LineWidth',1);
p6 = plot(0:Tplot,E6,'c-','LineWidth',1);
hold off
set(gca, 'YScale', 'log')
legend([p1,p2,p3,p4,p6],'filtering','smoothing','turnpike','dMHE','AE','NumColumns',3)

%% figure 3D traj
pt1 = 1;
pt2 = 950;
lw = 1.2;
ms = 5;
lscale = 170;
lblack = [lscale,lscale,lscale]/255;
fZ = create_fig(12,9,12);
hold on
py = plot3(sim_Y(1,pt1:pt2),sim_Y(2,pt1:pt2),sim_Y(3,pt1:pt2),'.','MarkerSize',ms,'Color',lblack);
px = plot3(sim_X(1,pt1:pt2),sim_X(2,pt1:pt2),sim_X(3,pt1:pt2),'-','LineWidth',lw,'Color','r');
pe1 = plot3(MHE_X_3_d0(1,pt1:pt2),MHE_X_3_d0(2,pt1:pt2),MHE_X_3_d0(3,pt1:pt2),'-.','LineWidth',lw,'Color','b');
peA = plot3(AE_X(1,pt1:pt2),AE_X(2,pt1:pt2),AE_X(3,pt1:pt2),'-','LineWidth',lw,'Color','c');
hold off
xlim([-6,0.2])
ylim([-4.5,2.2])
zlim([-6,0.2])
xlabel('$z_1$')
ylabel('$z_2$')
zlabel('$z_3$')
ax1 = gca;
set(ax1, 'ZDir','reverse')
ax1.View = [33.820438877831933,27.426258690137804];
ax1.CameraPosition = [23.6264527273184,-43.93746395360244,-27.63121912503887];

% small figure
height_x2 = 6;
width_x2 = 9;
pt1 = 870;
pt2 = 950;
ms = 6;
fZ2 = create_fig(12,height_x2,width_x2);
hold on
py = plot3(sim_Y(1,pt1:pt2),sim_Y(2,pt1:pt2),sim_Y(3,pt1:pt2),'.','MarkerSize',ms,'Color',lblack);
px = plot3(sim_X(1,pt1:pt2),sim_X(2,pt1:pt2),sim_X(3,pt1:pt2),'-','LineWidth',lw,'Color','r');
pe1 = plot3(MHE_X_3_d0(1,pt1:pt2),MHE_X_3_d0(2,pt1:pt2),MHE_X_3_d0(3,pt1:pt2),'.-.','LineWidth',lw,'MarkerSize',ms,'Color','b');
peA = plot3(AE_X(1,pt1:pt2),AE_X(2,pt1:pt2),AE_X(3,pt1:pt2),'.-','LineWidth',lw,'MarkerSize',ms,'Color','c');
hold off
xticks([])
yticks([])
zticks([])
ax2 = gca;
set(ax2, 'ZDir','reverse')
ax2.View = [47.569016851243504,45.343697237798892];
ax2.CameraPosition = [9.64854989418777,-6.645362626484468,-11.694090936015817];


%% helpers
function fun_jac = get_jacobian(p)
    x = casadi.SX.sym('x',p.n,1);
    u = casadi.SX.sym('u',p.m,1);
    f = p.f(x,u,zeros(p.q,1));
    jac_f = jacobian(f,x);
    fun_jac = casadi.Function('jac_f',{x,u},{jac_f});
end

function P = EKF_update(P,X,U,cost,p)

    A = p.Afun(X,U);
    C = p.C;
    Q = inv(cost.Q);
    R = inv(cost.R);

    P = A*P*A'+Q;
    K = P*C'/(C*P*C'+R);
    P = (eye(p.n)-K*C)*P;
    P = full(P);
end

function fig = create_fig(fontsize,height,width)

    fig = figure; 
    
    % Fonts
    set(fig,'DefaultAxesTickLabelInterpreter','latex')
    set(fig,'DefaultLegendInterpreter','latex')
    set(fig,'defaultTextInterpreter','latex')
    fig.Units = 'centimeters';
    box on
    grid off
    set(gca,'Color','none','FontName','Times','FontSize',fontsize)
    set(gcf, 'Color', 'w');
    
    % Dimensions
    plotsize = get(fig, 'Position');
    pos = [plotsize(1), plotsize(2), width, height];
    set(fig, 'Position', pos); 
end

