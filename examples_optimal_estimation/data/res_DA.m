% Results for journal paper

clear; clc; close all

%% read
tab_res = zeros(11,3);

load('res_DA_20251009_s1')
tab_res(1:4,1) = round(RES.RES_J',3);
tab_res(1:4,2) = round(RES.RES_SSE',2);
tab_res(1:4,3) = round(RES.RES_comp_time',3);
tab_n(1:4) = PAR.n;
tab_p(1:4) = PAR.p;


load('res_DA_20251009_s2')
tab_res(5:8,1) = round(RES.RES_J',3);
tab_res(5:8,2) = round(RES.RES_SSE',2);
tab_res(5:8,3) = round(RES.RES_comp_time',3);
tab_n(5:8) = PAR.n;
tab_p(5:8) = PAR.p;

load('res_DA_20251009_s3')
tab_res(9:11,1) = round(RES.RES_J(2:end)',3);
tab_res(9:11,2) = round(RES.RES_SSE(2:end)',2);
tab_res(9:11,3) = round(RES.RES_comp_time(2:end)',3);
tab_n(9:11) = PAR.n;
tab_p(9:11) = PAR.p;


%% write
fileID = fopen('file.txt','w');
formatSpec = '%2.0f & %2.0f & %8.3f & %8.2f & %8.3f  \\\\ \n';
for i=1:size(tab_res,1)
    fprintf(fileID,formatSpec,tab_n(i),tab_p(i),...
        tab_res(i,1),tab_res(i,2),tab_res(i,3));
end
fclose(fileID);
