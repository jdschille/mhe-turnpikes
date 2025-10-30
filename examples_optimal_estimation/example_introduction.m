% Finite-horizon estimation vs. omniscient infinite-horizon benchmark

clear; clc; close all
import casadi.*

%% Settings

% General
print_fig = false;
PATH_FIGURES = 'plots/';

Nmax = 30;
Ni = 10;
T = Nmax+2*Ni;

% cost function
cost.P = 0;
cost.Q = 1;
cost.R = 1;
cost.G = 1;

%% Parameters: unstable scalar LTI system
p.n = 1; % x
p.m = 0; % u
p.q = 1; % w
p.p = 1; % y
p.f = @(x,u,w) x(1) + w;
p.f_inv = @(x,u,w) x(1) - w;
p.h = @(x,u,v)  x(1) + v;
sim_x0 = 10; % true initial state
bar_x0 = 1; % prior guess

% constraints (inf everywhere -> no constraints)
Z.x = repmat([-inf inf],p.n,1);
Z.w = [-ones(p.q,1) ones(p.q,1)]*inf;
Z.v = [-ones(p.p,1) ones(p.p,1)]*inf;

%% Simulate system

sim_X = inf(p.n,T+1);
sim_X(:,Ni+1) = sim_x0;
sim_U = zeros(p.m,T+1);
sim_Y = zeros(p.p,T+1);

% disturbance
sim_W = ones(p.q,T);
sim_V = ones(p.p,T+1);
for i = Ni+1:T
    sim_X(:,i+1) = p.f(sim_X(:,i),sim_U(:,i),sim_W(:,i));
end
for i = Ni:-1:1
    sim_X(:,i) = p.f_inv(sim_X(:,i+1),sim_U(:,i),sim_W(:,i));
end

% measurements
for i = 1:T+1
    sim_Y(:,i) = p.h(sim_X(:,i),sim_U(:,i),sim_V(:,i));       
end

%% FIE solution with full data
tic
IHE_cost = cost;
IHE_cost.G = zeros(p.p);
IHE_solver = NLP.create(T,cost,p);
IHE_par.U = sim_U;
IHE_par.Y = sim_Y;
IHE_par.x0 = bar_x0;
IHE_warmstart.X = zeros(p.n,T+1);
IHE_warmstart.W = zeros(p.q,T);
IHE_solution = NLP.solve(IHE_solver,IHE_warmstart,IHE_par,Z);
comp_time_IHE = toc;

%% Crop data
sim_X = sim_X(Ni+1:T-Ni+1);
sim_W = sim_W(Ni+1:T-Ni);
sim_V = sim_V(Ni+1:T-Ni+1);
sim_Y = sim_Y(Ni+1:T-Ni+1);
FIE_X = IHE_solution.X(Ni+1:T-Ni+1);


%% Optimal estimation

% create figures
x_lim = [0,Nmax];
y_lim = [-0.045,0.71];
height = 6;
width = 9;
fontsize = 9;
fe = create_fig(fontsize,x_lim,y_lim,height,width);
%ae = axes;
hold on
plot([0,Nmax],[0,0],'b-','LineWIdth',1)
lscale = 170;
llscale = 225;
lred = [255,lscale,lscale]/255;

% OEP
tau = 1;
for N = 5:5:30

    % create NLP 
    solver = NLP.create(N,cost,p);  
            
    % current parameters
    parameters.U = sim_U(:,tau:tau+N);
    parameters.Y = sim_Y(:,tau:tau+N);
    parameters.x0 = bar_x0; 
    
    % Solve NLP   
    warmstart.X = zeros(p.n,N+1);
    warmstart.W = zeros(p.n,N);
    solution = NLP.solve(solver,warmstart,parameters,Z);
    XT = solution.X;
    WT = solution.W;
    TT = tau-1:tau+N-1;
    ET = abs(FIE_X(:,tau:tau+N)-XT);
    
    if N==30
        plotcolor = 'r';
    else
        plotcolor = lred;
    end

    % plot in fig-error states
    plot(TT,ET,'-or','LineWidth',1,'Color',plotcolor);
    
end

hold off

if print_fig
    name_str = [PATH_FIGURES 'example_OE_mot.pdf'];
    exportgraphics(fe,name_str)
end



%Helpers
function fig = create_fig(fontsize,x_lim,y_lim,height,width)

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
    xlim(x_lim)
    ylim(y_lim)
    xlabel('$j$', 'FontName', 'Times','FontSize',fontsize)
    ylabel('$|\hat{x}_j^*-x^{\infty}_j|$', 'FontName', 'Times','FontSize',fontsize)
    plotsize = get(fig, 'Position');
    pos = [plotsize(1), plotsize(2), width, height];
    set(fig, 'Position', pos); 
    %subplot('Position',pos);
end
