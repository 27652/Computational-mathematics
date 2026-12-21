% Run in MATLAB from this directory after executing ../benchmark.sh.
% The original RPN-CG MATLAB algorithm is retained, with counting only
% and raw (not thresholded) X for evaluation. Timing excludes diagnostics.
clear; clc;
here = fileparts(mfilename('fullpath'));
addpath(here);
inputdir = fullfile(here,'..','benchmark-build');
if ~isfile(fullfile(inputdir,'B.csv')), inputdir=fullfile(here,'..','results'); end
B = readmatrix(fullfile(inputdir,'B.csv'));
X0 = readmatrix(fullfile(inputdir,'X0.csv'));
option.n=size(B,2); option.r=size(X0,2); option.mu=0.8;
option.tol=1e-6; option.stop=1e-6; option.maxiter=1000;
option.x0=X0; option.outputgap=100000;
fid=fopen(fullfile(here,'matlab_results.csv'),'w');
fprintf(fid,'method,repeat,iter,seconds,objective,prox_residual,feasibility,sparsity,nf,ng_nonsmooth,ngrad,nH,nprox,njac,nR\n');
for rep=1:3
    [X,fs,~,iter,sparse,time,~,c,residual]=driver_rpncg_counted(B,option);
    F=-norm(B*X,'fro')^2+option.mu*sum(abs(X(:)));
    feas=norm(X'*X-eye(size(X,2)),'fro');
    fprintf(fid,'MATLAB_RPNCG,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d,%d,%d,%d,%d\n',rep,iter,time,F,residual,feas,sparse,c.nf,c.ng_nonsmooth,c.ngrad,c.nH,c.nprox,c.njac,c.nR);
end
fclose(fid);
