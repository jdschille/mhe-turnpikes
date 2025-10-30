% CSTR: boxplot of estimation results

clear; clc; close all

% general settings
load('CSTR_res_20251028.mat')
print_fig = true;
PATH_FIGURES = '../plots/';

% pre-process data, mostly to exclude simulations where EKF/RTS estimates
% contain very large outliers (or NaN)
RES_SSE(:,5) = [];
RES_SSE(any(isnan(RES_SSE), 2), :) = [];
RES_SSE((RES_SSE(:,end)>=340),:) = [];
Nsim = size(RES_SSE,1);

%RES_SSE = [MHE1 MHE2 MHE3 dMHE1 AE FIE EKF RTS_d1 RTS_AE]
SSE = [RES_SSE(:,1:3),RES_SSE(:,7),...
    RES_SSE(:,4),RES_SSE(:,8),RES_SSE(:,5),RES_SSE(:,9),RES_SSE(:,6)];

% figure settings
height = 6.6;
width = 9.9;
fontsize = 9;

%% figure
fig = figure; 
set(fig,'DefaultAxesTickLabelInterpreter','tex')
set(fig,'DefaultLegendInterpreter','tex')
set(fig,'defaultTextInterpreter','tex')
fig.Units = 'centimeters';
orange = [1,0.65,0];
colors = {'b';'k';'r';orange;'m';'m';'c';'c';'g'};
hold on
for i = 1:size(SSE,2)
    boxchart(i*ones(size(SSE,1),1),SSE(:,i)/1e2,...
        "BoxFaceColor",colors{i,:},"MarkerColor",colors{i,:},"MarkerStyle",'.');
end
hold off
box on
grid on
set(gca,'Color','none','FontName','Times','FontSize',fontsize)
set(gcf, 'Color', 'w');
xticklabels({'filtering','smoothing','turnpike','EKF',...
    'δMHE, δ=1','RTS, δ=1','δMHE, δ=N/2','RTS, δ=N/2','IHE'})
ylim([1.5,4.2])
plotsize = get(fig, 'Position');
pos = [plotsize(1), plotsize(2), width, height];
set(fig, 'Position', pos); 
ylabel('SSE/10^2', 'FontName', 'Times','FontSize',fontsize,'Interpreter','tex')

if print_fig
    name_str = [PATH_FIGURES 'example_MHE_CSTR_SSE.pdf'];
    exportgraphics(fig,name_str)
end
