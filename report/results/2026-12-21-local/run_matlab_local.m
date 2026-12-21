% Run independently of the historical CSV: never overwrite supplied results.
% From repository root: matlab -singleCompThread -batch "run('report/results/2026-12-21-local/run_matlab_local.m')"
here = fileparts(mfilename('fullpath'));
root = fileparts(fileparts(fileparts(here)));
addpath(fullfile(root, 'report', 'matlab-benchmark'));
B = readmatrix(fullfile(root, 'report', 'results', 'B.csv'));
X0 = readmatrix(fullfile(root, 'report', 'results', 'X0.csv'));
option.n = size(B,2); option.r = size(X0,2); option.mu = 0.8;
option.tol = 1e-6; option.stop = 1e-6; option.maxiter = 1000;
option.x0 = X0; option.outputgap = 100000;
fid = fopen(fullfile(here, 'matlab_results_local.csv'), 'w');
assert(fid >= 0, 'Cannot write local MATLAB experiment CSV');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'method,repeat,iter,seconds,objective,prox_residual,feasibility,sparsity,nf,ng_nonsmooth,ngrad,nH,nprox,njac,nR\n');
for rep = 1:3
    [X,~,~,iter,sparse,time,~,c,residual] = driver_rpncg_counted(B, option);
    F = -norm(B*X,'fro')^2 + option.mu*sum(abs(X(:)));
    feas = norm(X'*X-eye(size(X,2)),'fro');
    fprintf(fid, 'MATLAB_RPNCG,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%d,%d,%d,%d,%d,%d,%d\n', ...
        rep,iter,time,F,residual,feas,sparse,c.nf,c.ng_nonsmooth,c.ngrad,c.nH,c.nprox,c.njac,c.nR);
    fprintf('LOCAL_MATLAB_REPEAT_%d_DONE\n', rep);
end
