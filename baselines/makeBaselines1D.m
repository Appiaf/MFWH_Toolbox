function makeBaselines1D(varargin)
% makeBaselines1D: baselines of the old 1D MFWH code (Fall2026/1D WaveHoltz Algorithm)
% for the regression tests of the new code (step A0).
% Calls the old functions in the same order as MWHF.m (nothing in the old folder is
% changed). The FPI loop and the MATLAB gmres call (gmrestype = 2) are copied from
% FPIWaveHoltz.m / GmresWaveHoltz.m so that V can be saved (the old functions do not
% return it).
% One .mat per case in baselines/1D/:
%   <Order>_<schemeOption>_<optFilterType>_Nf<Nf>_Nx<Nx>_Np<Np1>.mat
% Run by-products (the mu plots of getMFConvergenceRate) go to scratch/baselineRun.
clc; close all;
set(0,'DefaultFigureVisible','off');
oldDir  = '/Users/appiahfrancis/Library/CloudStorage/Dropbox/Fall2026/1D WaveHoltz Algorithm';
toolDir = '/Users/appiahfrancis/Library/CloudStorage/Dropbox/MFWH_Toolbox';
addpath(oldDir);
outDir  = fullfile(toolDir,'baselines','1D');
runDir  = fullfile(toolDir,'scratch','baselineRun');
if ~isfolder(fullfile(runDir,'img')), mkdir(fullfile(runDir,'img')); end
cd(runDir);

%% ------- cases (defaults of MWHF.m, Nf = 1, 2, 3 from freqArray)
opt.Nx        = 128;
opt.Np1       = 1;
opt.freqArray = [5.1 10.1 15.1];
opt.Orders    = {'second','fourth'};
opt.schemes   = {'explicit','implicit'};
opt.filters   = {'original','leastsquare'};
opt.Nfs       = 1:3;
for i = 1:nargin
    opt = assignCommandLineOption(varargin{i}, opt, 1);
end

nCase = 0;
for io = 1:numel(opt.Orders)
for is = 1:numel(opt.schemes)
for iflt = 1:numel(opt.filters)
for Nf = opt.Nfs
    nCase = nCase + 1;
    %% ------- gpar as in MWHF.m
    gpar = struct();
    gpar.Nx            = opt.Nx;
    gpar.BadEigen      = 0;
    gpar.lambda0       = 0;
    gpar.kev           = 6;
    gpar.formExpMat    = 0;
    gpar.nullCoef      = 0;
    gpar.freqArray     = opt.freqArray(1:Nf);
    gpar.Order         = opt.Orders{io};
    gpar.schemeOption  = opt.schemes{is};
    gpar.filterType    = "implicit";
    gpar.optFilterType = opt.filters{iflt};
    gpar.funcOption    = 2;             % WaveHoltz forcing
    gpar.HOption       = 2;
    gpar.Np1           = opt.Np1;
    gpar.c             = 1;
    gpar.plotOption    = 0;
    gpar.gmrestype     = 2;             % MATLAB gmres
    name = sprintf('%s_%s_%s_Nf%d_Nx%d_Np%d', gpar.Order, gpar.schemeOption, ...
        gpar.optFilterType, Nf, gpar.Nx, gpar.Np1);
    fprintf('\n=============== case %d: %s\n', nCase, name);
    B = struct('name',name,'gpar',gpar,'ok',false,'msg','');
    try
        %% -------- general parameters and mesh (MWHF.m)
        gpar.xa = 0;  gpar.xb = 1;
        gpar.numfreqArray = length(gpar.freqArray);
        par = meshWaveHoltz(gpar);
        par.a = [25,100,225,350]; par.b = [15,15,15,15]; par.x0 = [.6,.4,.55,.5];
        par.debug = 0;
        par.sigma = sigma(par);
        par.optFilterType = gpar.optFilterType;
        par.plotOption    = gpar.plotOption;
        [par.a0,par.s0,par.c0] = BetaCoef(par);
        par.coefBetaFunc = coefficientBetaFunc(par);
        [dlam, par.dvec] = getEigenvalues(par,gpar);
        par.rate = getMFConvergenceRate(dlam,gpar,par);
        close all;
        func = test_functions(par,gpar);
        %% -------- Helmholtz solutions
        par.UHelmholtz = zeros(par.Ntot, par.numfreqArray);
        for freq = 1:par.numfreqArray
            par.UHelmholtz(:,freq) = Helmholt(gpar,par,freq);
        end
        UHelmholtz = par.UHelmholtz;
        if strcmp(gpar.schemeOption,'implicit')
            par.dA = FormWaveMatrix(par,gpar);
        else
            par.dA = 0;
        end
        par.V1 = zeros(par.Ntot,1);
        %% -------- FPI (loop of FPIWaveHoltz.m)
        InitialV = zeros(par.Ntot,par.numfreqArray);
        max_it = 200; tolF = 1e-12;
        itr_err = zeros(max_it,1);
        tic;
        for k = 1:max_it
            if strcmp(gpar.schemeOption,'explicit')
                [~,V] = expWavesolver2nd(InitialV,par,func);
            else
                [~,V] = impWavesolver2nd(InitialV,par,func);
            end
            itr_err(k) = sqrt(1/(par.numfreqArray*par.Ntot))*norm(V(:)-InitialV(:));
            InitialV = V;
            if itr_err(k) < tolF, break; end
        end
        FPI.time    = toc;
        FPI.itr     = k;
        FPI.itr_err = itr_err(1:k);
        FPI.V       = V;
        FPI.err     = max(abs(V-UHelmholtz))./max(abs(UHelmholtz));
        %% -------- GMRES (gmrestype = 2 branch of GmresWaveHoltz.m)
        tolG = 1e-11;
        tic;
        if strcmp(gpar.schemeOption,'explicit')
            [~,bsol] = expWavesolver2nd(0*UHelmholtz,par,func);
        else
            [~,bsol] = impWavesolver2nd(0*UHelmholtz,par,func);
        end
        b  = reshape(bsol,[],1);
        fe = @(x) blackBox(x,par,func,b,gpar);
        [v_vec,flag,relres,iter,resvec] = gmres(fe,b,50,tolG,10,[],[]);
        GM.time   = toc;
        GM.V      = reshape(v_vec, par.Ntot, par.numfreqArray);
        GM.flag   = flag;
        GM.relres = relres;
        GM.iter   = iter;
        GM.resvec = sqrt(1/(par.numfreqArray*par.Ntot))*resvec;
        GM.err    = max(abs(GM.V-UHelmholtz))./max(abs(UHelmholtz));
        %% -------- what is saved
        B.x = par.x;  B.dx = par.dx;  B.dt = par.dt;  B.nStep = par.nStep;
        B.tFinal = par.tFinal;  B.tFinals = par.tFinals;
        B.correctedfreqArray = par.correctedfreqArray;
        B.a0 = par.a0;  B.s0 = par.s0;  B.c0 = par.c0;
        B.sigma = par.sigma;  B.coefBetaFunc = par.coefBetaFunc;
        B.dlam = dlam;  B.rate = par.rate;
        B.UHelmholtz = UHelmholtz;
        B.FPI = FPI;  B.GM = GM;
        B.ok = true;
        fprintf('FPI: itr %d, err %s | GMRES: flag %d, iter [%d %d], err %s\n', ...
            FPI.itr, sprintf('%.2e ',FPI.err), GM.flag, GM.iter, sprintf('%.2e ',GM.err));
    catch ME
        B.msg = ME.message;
        fprintf('FAILED: %s\n', ME.message);
    end
    B.date = datestr(now);
    save(fullfile(outDir,[name '.mat']), '-struct', 'B');
end
end
end
end
fprintf('\n%d cases saved in %s\n', nCase, outDir);
return
end
