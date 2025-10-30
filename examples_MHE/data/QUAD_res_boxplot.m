% Quadrotor: boxplot of estimation results

clear; clc; close all

load('QUAD_res_20251028.mat')

% figure settings
print_fig = true;
PATH_FIGURES = '../../../paper/plots/';

% pre-process data, exclude extreme outliers
RES_SSE((RES_SSE(:,2)>=26),:) = [];
Nsim = size(RES_SSE,1);


%% figure
height = 6.6;
width = 9.9;
fontsize = 9;
colors = {'b';'k';'r';'m';'m';'c';'g'};

fig = figure; 
set(fig,'DefaultAxesTickLabelInterpreter','tex')
set(fig,'DefaultLegendInterpreter','tex')
set(fig,'defaultTextInterpreter','tex')
fig.Units = 'centimeters';
hold on
for i = 1:size(RES_SSE,2)
    boxchart(i*ones(size(RES_SSE,1),1),RES_SSE(:,i)/10,...
        "BoxFaceColor",colors{i,:},"MarkerColor",colors{i,:},"MarkerStyle",'.');
end
hold off
box on
grid on
set(gca,'Color','none','FontName','Times','FontSize',fontsize)
set(gcf, 'Color', 'w');
%ylim([0.5,2.7])
xticklabels({'filtering','smoothing','turnpike','δMHE, δ=1','δMHE, δ=3','δMHE, δ=N/2','IHE'})
plotsize = get(fig, 'Position');
pos = [plotsize(1), plotsize(2), width, height];
set(fig, 'Position', pos); 
ylabel('SSE/10', 'FontName', 'Times','FontSize',fontsize,'Interpreter','tex')

if print_fig
    name_str = [PATH_FIGURES 'example_MHE_quadrotor_SSE.pdf'];
    exportgraphics(fig,name_str)
end
