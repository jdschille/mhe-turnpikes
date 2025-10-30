% Batch estimation for large LTI systems

clear; clc; close all

%% Settings
n_s = [50,100,200]; % dimension of states x
p_s = [20,40,80]; % dimension of outputs y
m = 30; % dimension of inputs u

% show figures
save_res = false;
plot_error = false;
plot_TP = false;
print_TP = false;

% select case for system dimensions
s = 1;
n = n_s(s);
p = p_s(s);

% fixed random seed
rng_seed = 1234;
rng(rng_seed);

% define LTI system
sys = drss(n,p,m);
if rank(obsv(sys))~=n, warning('(A,C) not observable'); end
[A,B,C,D] = ssdata(sys);
D=D*0;

% Settings
N = 150;
DELTA = N/2-5;
k = 32;
T = N+(k+1)*(2*DELTA+1)+1; %+1 because of matlab indexing

% cost function
Q = eye(n);
R = eye(p);
G = eye(p);

%% Simulate system

% initial state
sim_x0 = zeros(n,1); 

% process noise sampled from Laplace distribution
b = 0.01;
sim_W = b*sign(rand(n,T-1)-0.5).*log(1-2*abs(rand(n,T-1)-0.5));

% measurement noise sampled from normal distribution + impulsive noise
sim_V = 0.1*randn(p,T);
noise_density = 0.02; % impulsive noise affects approx. 5 % of samples
sim_V = sim_V -0.5*imnoise(zeros(size(sim_V)),"salt & pepper",noise_density);

% simulate system
sim_X = zeros(n,T);
sim_X(:,1) = sim_x0;
sim_U = zeros(m,T);
sim_Y = zeros(p,T);
for i = 1:T-1

    sim_U(:,i) = sin(1e-2*(i-1))*1e-2;
    sim_W(:,i) = sim_W(:,i) + sin(1e-1*(i-1))*1e-3; % add determ. noise

    sim_X(:,i+1) = A*sim_X(:,i) + B*sim_U(:,i) + sim_W(:,i);
    sim_Y(:,i) = C*sim_X(:,i) + D*sim_U(:,i) + sim_V(:,i); 
end
sim_Y(:,T) = C*sim_X(:,T) + D*sim_U(:,T) + sim_V(:,T); 


%% FIE solution with full data
FIE_X = zeros(n,T);
tic
if s<3
    [FIE_sol,FIE_X] = solve_QP(T,n,m,A,B,C,D,Q,R,G,sim_U,sim_Y);
end
comp_time_FIE = toc;

%% Approximate estimator
QP_t = N+1:2*DELTA+1:T; % times at which truncated problems are solved

tic % start measuring time (including data pre-processing)

% pre-compute constant matrices used in QPs
QP_H = 2*blkdiag(sparse(C'*G*C),kron(eye(N),sparse(C'*R*C)),kron(eye(N),sparse(Q)));
QP_H = (QP_H+QP_H')/2; % ensure symmetry
QP_f1 = blkdiag(sparse(2*C'*G*D),kron(eye(N),sparse(2*C'*R*D)));
QP_f2 = blkdiag(sparse(-2*C'*G),kron(eye(N),sparse(-2*C'*R)));
QP_f3 = repmat(sparse(0),n*(N),1);
QP_Aeq = horzcat([kron(eye(N),sparse(eye(n))),sparse(zeros((N)*n,n))] ...
    -[sparse(zeros((N)*n,n)) kron(eye(N),sparse(A))],...
    -kron(eye(N),sparse(eye(n))));
QP_beq1 = kron(eye(N),sparse(B));

% pre-compute data-dependent matrices used in QPs
idx = 1;
QP_f = nan((N+1)*n+N*n,length(QP_t));
QP_beq = nan(N*n,length(QP_t));
for t = QP_t
    par_U = reshape(fliplr(sim_U(:,t-N:t)),(N+1)*m,1);
    par_Y = reshape(fliplr(sim_Y(:,t-N:t)),(N+1)*p,1);
    QP_f(:,idx) = [QP_f1*par_U + QP_f2*par_Y; QP_f3];  %in (T+1)n + Tn    
    QP_beq(:,idx) = QP_beq1*par_U(m+1:end); % in Tn
    idx = idx+1;
end
QP_f = sparse(QP_f);
QP_beq = sparse(QP_beq);

% solve QPs in parallel (requires Parallel Computing Toolbox)
%par_workers = 16; % use for max. number of workers
%parfor (i = 1:size(QP_f,2), par_workers)
parfor i = 1:size(QP_f,2)

    % Solve QP   
    Xsol = quadprog(QP_H,QP_f(:,i),[],[],QP_Aeq,QP_beq(:,i),[],[],[],...
        optimset('Display', 'off'));

    % save states
    XT(:,i) = Xsol(1:(N+1)*n);
end

% construct approximate estimator from QP solutions
AE_X = nan(size(sim_X));
for i = 1:size(QP_f,2)

    Xtemp = fliplr(reshape(XT(:,i),n,N+1));

    % Update AE
    switch i
        case 1
            AE_X(:,1:N/2+1+DELTA) = Xtemp(:,1:N/2+1+DELTA);
        case size(QP_f,2)
            AE_X(:,T-N/2-DELTA:end) = Xtemp(:,end-N/2-DELTA:end);
        otherwise
            AE_X(:,QP_t(i)-N/2-DELTA:QP_t(i)-N/2+DELTA) = Xtemp(:,N/2+1-DELTA:N/2+1+DELTA);
    end
end

comp_time_AE = toc;

%% Kalman filter and fixed-interval RTS smoother

% initial state and covariance
cov_x0 = 1e3;
KF_x0 = randn(n,1)*sqrt(cov_x0);
KF_P0 = eye(n)*cov_x0;

% structs for convenience
par.A = A;
par.B = B;
par.C = C;
par.D = D;
cost.Q = Q;
cost.R = R;

% holders
KF_X_pred = nan(n,T); % forward prediction estimate
KF_P_pred = nan(n,n,T); % forward prediction covariance
KF_X = nan(n,T); % forward filtering estimate
KF_P = nan(n,n,T); % forward filtering covariance
RTS_X = nan(n,T-N/2); % RTS estimate

tic

% initialize EKF
KF_X_pred(:,1) = KF_x0;
KF_P_pred(:,:,1) = KF_P0;
[KF_xfk,KF_Pfk] = RTS.filter(KF_x0,KF_P0,sim_U(:,1),sim_Y(:,1),cost,par);
KF_X(:,1) = KF_xfk;
KF_P(:,:,1) = KF_Pfk;

for i = 2:T

    % forward propagation
    u = sim_U(:,i-1);
    [KF_xfk,KF_Pfk] = RTS.predict(KF_xfk,KF_Pfk,u,cost,par);
    KF_X_pred(:,i) = KF_xfk;
    KF_P_pred(:,:,i) = KF_Pfk;

    % forward measurement update
    u = sim_U(:,i);
    y = sim_Y(:,i);
    [KF_xfk,KF_Pfk] = RTS.filter(KF_xfk,KF_Pfk,u,y,cost,par);
    KF_X(:,i) = KF_xfk;
    KF_P(:,:,i) = KF_Pfk;

end

comp_time_KF = toc;


% backward smoothing
RTS_xbk = KF_X(:,T);
RTS_Pbk = KF_P(:,:,T);
RTS_X(:,T) = RTS_xbk;
for j = T-1:-1:1

    xf_j = KF_X(:,j);
    Pf_j = KF_P(:,:,j);
    xf_pred_jp1 = KF_X_pred(:,j+1);
    Pf_pred_jp1 = KF_P_pred(:,:,j+1);
    [RTS_xbk,RTS_Pbk] = RTS.smooth(RTS_xbk,RTS_Pbk,xf_j,Pf_j,xf_pred_jp1,Pf_pred_jp1,par);    
    RTS_X(:,j) = RTS_xbk;
end

comp_time_RTS = toc;


%% postprocessing

% compute errors
error_FIE = vecnorm(sim_X-FIE_X);
error_AE = vecnorm(sim_X-AE_X);
error_KF = vecnorm(sim_X-KF_X);
error_RTS = vecnorm(sim_X-RTS_X);

% compute disturbance input
FIE_W = compute_W(FIE_X,sim_U,A,B);
AE_W = compute_W(AE_X,sim_U,A,B);
KF_W = compute_W(KF_X,sim_U,A,B);
RTS_W = compute_W(RTS_X,sim_U,A,B);

% compute performance and save results
RES_J(1) = compute_J(FIE_X,FIE_W,sim_U,sim_Y,Q,R,G,C,D);
RES_J(2) = compute_J(AE_X,AE_W,sim_U,sim_Y,Q,R,G,C,D);
RES_J(3) = compute_J(KF_X,KF_W,sim_U,sim_Y,Q,R,G,C,D);
RES_J(4) = compute_J(RTS_X,RTS_W,sim_U,sim_Y,Q,R,G,C,D);
RES_SSE(1) = (sum(vecnorm(FIE_X-sim_X).^2));
RES_SSE(2) = (sum(vecnorm(AE_X-sim_X).^2));
RES_SSE(3) = round(sum(vecnorm(KF_X-sim_X).^2),3);
RES_SSE(4) = round(sum(vecnorm(RTS_X-sim_X).^2),3);
RES_SNE(1) = round(sum(vecnorm(FIE_X-sim_X)),3);
RES_SNE(2) = round(sum(vecnorm(AE_X-sim_X)),3);
RES_SNE(3) = round(sum(vecnorm(KF_X-sim_X)),3);
RES_SNE(4) = round(sum(vecnorm(RTS_X-sim_X)),3);
RES_comp_time(1) = comp_time_FIE;
RES_comp_time(2) = comp_time_AE;
RES_comp_time(3) = comp_time_KF;
RES_comp_time(4) = comp_time_RTS;

% Compute percentage increase
RES_perc_J = get_perc_increase(RES_J);
RES_perc_SSE = get_perc_increase(RES_SSE);

%% Plot errors
if plot_error
    figure;
    hold on
    plot(error_FIE,'b')
    plot(error_AE,'r-.')
    plot(error_KF,'g--')
    plot(error_RTS,'c-.')
    hold off
    legend('FIE','AE','KF','RTS')
end

%% plot solutions optimal vs. truncated
TP_idx = 20;
if plot_TP
    height = 5;
    width = 8.9;
    fontsize = 9;
    fe = create_fig(fontsize,height,width);
    tiledlayout(1,2,"TileSpacing","loose","Padding","tight")

    nexttile
    xlabel('$j$', 'FontName', 'Times','FontSize',fontsize)
    ylabel('$\big|\zeta_N^x(j,d_{\tau:\tau+N})-\hat{x}^*_{\tau+j}\big|$', 'FontName', 'Times','FontSize',fontsize)
    set(gca,'Layer','top')
    hold on
    boxc = rectangle('Position', [N/2-DELTA, 0, 15, 1.5], 'EdgeColor','none','LineWidth',2,"FaceColor", [0.9,1,1]);
    plot([N/2-DELTA,N/2-DELTA],[0,1.5],'c','LineWidth',1.2)
    for P_Qi = 1:length(QP_t)
        P_t = QP_t(P_Qi);
        P_t_int = 0:N;
        P_FIE = FIE_X(:,P_t-N:P_t);
        P_AE = fliplr(reshape(XT(:,P_Qi),n,N+1));
        P_ERR = vecnorm(P_AE-P_FIE);
        plot(P_t_int(1:21),P_ERR(1:21),'-','LineWidth',0.4,'Color',[1 0.5 0.5])
    end
    for P_Qi = 1:length(QP_t)
        P_t = QP_t(P_Qi);
        P_t_int = 0:N;
        P_FIE = FIE_X(:,P_t-N:P_t);
        P_AE = fliplr(reshape(XT(:,P_Qi),n,N+1));
        P_ERR = vecnorm(P_AE-P_FIE);
        plot(P_t_int(1:TP_idx+1),P_ERR(1:TP_idx+1),'.','MarkerSize',8,'MarkerEdgeColor','r')
    end
    hold off
    box on

    nexttile
    xlabel('$j$', 'FontName', 'Times','FontSize',fontsize)
    set(gca,'Layer','top')
    hold on
    boxc = rectangle('Position', [P_t_int(end-TP_idx), 0, 15, 0.4], 'EdgeColor','none','LineWidth',2,"FaceColor", [0.9,1,1]);
    plot([N/2+DELTA,N/2+DELTA],[0,0.4],'c','LineWidth',1.2)
    for P_Qi = 1:length(QP_t)
        P_t = QP_t(P_Qi);
        P_t_int = 0:N;
        P_FIE = FIE_X(:,P_t-N:P_t);
        P_AE = fliplr(reshape(XT(:,P_Qi),n,N+1));
        P_ERR = vecnorm(P_AE-P_FIE);
        plot(P_t_int(end-TP_idx:end),P_ERR(end-TP_idx:end),'-','LineWidth',0.4,'Color',[1 0.5 0.5])
    end
    for P_Qi = 1:length(QP_t)
        P_t = QP_t(P_Qi);
        P_t_int = 0:N;
        P_FIE = FIE_X(:,P_t-N:P_t);
        P_AE = fliplr(reshape(XT(:,P_Qi),n,N+1));
        P_ERR = vecnorm(P_AE-P_FIE);
        plot(P_t_int(end-TP_idx:end),P_ERR(end-TP_idx:end),'.','MarkerSize',8,'MarkerEdgeColor','r')
    end
    hold off
    box on
    xlim([P_t_int(end-20),P_t_int(end)])
    yticks(0:0.1:04)

    if print_TP
        pause(1)
        name_str = 'plots/example_LTI_TP.pdf';
        exportgraphics(fe,name_str)
    end
end


%% save
if save_res
    close all
    PAR.n = n;
    PAR.p = p;
    PAR.m = m;
    PAR.s = s;
    PAR.A = A;
    PAR.B = B;
    PAR.C = C;
    PAR.N = N;
    PAR.DELTA = DELTA;
    PAR.k = k;
    PAR.T = T;
    PAR.Q = Q;
    PAR.R = R;
    PAR.G = G;
    PAR.rng_seed = rng_seed;
    PAR.prior_x0 = KF_x0;
    PAR.prior_P0 = KF_P0;
    RES.RES_J = RES_J;
    RES.RES_SSE = RES_SSE;
    RES.RES_SNE = RES_SNE;
    RES.RES_comp_time = RES_comp_time;
    namestr = ['data/res_DA_XXXXXXXX_s' num2str(s)];
    save(namestr,'PAR','RES')
end


%% Helpers

function [sol,Xsol] = solve_QP(N,n,m,A,B,C,D,Q,R,G,U,Y)

    disp('construct QP matrices')
    % construct QP matrices
    H = 2*blkdiag(sparse(C'*G*C),kron(eye(N-1),sparse(C'*R*C)),kron(eye(N-1),sparse(Q)));
    H = (H+H')/2; % ensure symmetry
    f = [blkdiag(sparse(2*C'*G*D),kron(eye(N-1),sparse(2*C'*R*D)))*reshape(fliplr(U),numel(U),1)...
     + blkdiag(sparse(-2*C'*G),kron(eye(N-1),sparse(-2*C'*R)))*reshape(fliplr(Y),numel(Y),1);...
     repmat(sparse(0),n*(N-1),1)];
    
    Aeq = horzcat([kron(eye(N-1),sparse(eye(n))),sparse(zeros((N-1)*n,n))] ...
        -[sparse(zeros((N-1)*n,n)) kron(eye(N-1),sparse(A))],...
        -kron(eye(N-1),sparse(eye(n))));
    beq = kron(eye(N-1),sparse(B))*reshape(fliplr(U(1:end-m)),numel(U(1:end-m)),1);
    
        disp('solve QP')

    % solve QP
    [sol.X,sol.fval,sol.exitflag,sol.output,sol.lambda] ...
        = quadprog(H,f,[],[],Aeq,beq,[],[],[],optimset('Display', 'off'));
    
    % extract data
    Xsol = fliplr(reshape(sol.X(1:N*n),n,N));
    
    disp('FIE finished')


end


function Wout = compute_W(X,U,A,B)

    T = size(X,2);
    W = zeros(size(X,1),T-1);
    for i = 1:T-1
        W(:,i) = X(:,i+1) - (A*X(:,i) + B*U(:,i));
    end
    Wout = W;
end

function Jout = compute_J(X,W,U,Y,Q,R,G,C,D)
    
    T = size(X,2);

    % Stage cost
    J = 0;
    for i = 1:T-1
        Dw = W(:,i);
        Dy = Y(:,i) - (C*X(:,i)-D*U(:,i));    
        J = J + (Dw'*Q*Dw + Dy'*R*Dy);
    end
    
    % terminal cost
    Dy = Y(:,T) - (C*X(:,T)-D*U(:,T));   
    J = J + Dy'*G*Dy;

    Jout = J;
end

function perc_out = get_perc_increase(RES)

    Icol = size(RES,2);
    perc = zeros(1,Icol);
    ref = RES(1,1);
    for j = 1:Icol
        perc(j) = round((RES(j)/ref-1)*100,1);
    end
    perc_out = perc;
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
