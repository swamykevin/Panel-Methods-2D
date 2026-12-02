%% COMPAREPANELMETHODS
% Compare two steady, incompressible 2-D airfoil panel formulations:
%   1) constant sources + a linearly varying nodal vortex sheet (CS-LVPM)
%   2) Hess-Smith constant sources + one global constant vortex strength

clear; clc; close all;

packageRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(packageRoot,'src'));

%% Configuration
cfg.nacaCode   = '6409';
cfg.nPanels    = 200;          % Must be even; boundary nodes = nPanels+1
cfg.aoaDeg     = -8:1:16;
cfg.Uinf       = 1.0;
cfg.nQuadrature = 32;
cfg.cpAoADeg   = 4;
cfg.makePlots  = true;
cfg.saveResults = true;

%% Shared geometry and influence matrices
geom = naca4Geometry(cfg.nacaCode,cfg.nPanels);
influence = buildInfluenceMatrices(geom,cfg.nQuadrature);

fprintf('\nInfluence-matrix consistency checks\n');
fprintf('  Constant-vortex normal duality error    : %.3e\n', ...
    influence.dualityNormalError);
fprintf('  Constant-vortex tangential duality error: %.3e\n', ...
    influence.dualityTangentialError);

%% Solve both methods on exactly the same geometry and AoA sweep
cslv = solveConstantSourceLinearVortex(geom,influence,cfg.aoaDeg,cfg.Uinf);
hess = solveHessSmith(geom,influence,cfg.aoaDeg,cfg.Uinf);

%% Comparison table
comparison = table(cfg.aoaDeg(:), ...
    cslv.CL(:),hess.CL(:),cslv.CL_KJ(:),hess.CL_KJ(:), ...
    cslv.CD(:),hess.CD(:),cslv.CM(:),hess.CM(:), ...
    'VariableNames',{'AoA_deg','CL_CSLV','CL_HessSmith', ...
    'CL_KJ_CSLV','CL_KJ_HessSmith','CD_CSLV','CD_HessSmith', ...
    'CM_CSLV','CM_HessSmith'});

fprintf('\nMethod comparison: NACA %s, %d panels\n', ...
    cfg.nacaCode,cfg.nPanels);
disp(comparison);

fprintf('Maximum |CL_CSLV-CL_HessSmith| : %.4e\n', ...
    max(abs(cslv.CL-hess.CL)));
fprintf('Maximum CS-LVPM boundary residual: %.4e\n', ...
    max(cslv.maxBoundaryResidual));
fprintf('Maximum Hess-Smith boundary residual: %.4e\n', ...
    max(hess.maxBoundaryResidual));
fprintf('Maximum CS-LVPM Kutta residual   : %.4e\n', ...
    max(abs(cslv.kuttaResidual)));
fprintf('Maximum Hess-Smith Kutta residual: %.4e\n\n', ...
    max(abs(hess.kuttaResidual)));

%% Save reproducible numerical output
if cfg.saveResults
    resultsDirectory = fullfile(packageRoot,'results');
    if ~exist(resultsDirectory,'dir')
        mkdir(resultsDirectory);
    end

    writetable(comparison,fullfile(resultsDirectory,'method_comparison.csv'));
    save(fullfile(resultsDirectory,'method_comparison.mat'), ...
        'cfg','geom','influence','cslv','hess','comparison');
end

%% Plots
if cfg.makePlots
    plotPanelMethodComparison(packageRoot,cfg,geom,cslv,hess);
end

