%% CONSTANT SOURCE + LINEARLY VARYING VORTEX PANEL METHOD
% Standalone driver corresponding to the supplied VortexPanelMethod.m,
% with a constant-source particular solution added before the linear-vortex
% circulation correction.

clear; clc; close all;

packageRoot = fileparts(mfilename('fullpath'));
addpath(fullfile(packageRoot,'src'));

%% User inputs
name       = '6409';
nPanels    = 200;          % Boundary nodes = nPanels+1
AOA_init   = -8;
AOA_final  = 16;
AOA_delta  = 1;
U_inf      = 1.0;
nQuadrature = 32;

AOA = AOA_init:AOA_delta:AOA_final;

%% Geometry, influences and solution
geom = naca4Geometry(name,nPanels);
influence = buildInfluenceMatrices(geom,nQuadrature);
solution = solveConstantSourceLinearVortex(geom,influence,AOA,U_inf);

results = table(AOA(:),solution.CL(:),solution.CL_KJ(:), ...
    solution.CD(:),solution.CM(:),solution.sourceFlux(:), ...
    solution.maxBoundaryResidual(:),solution.kuttaResidual(:), ...
    'VariableNames',{'AoA_deg','CL','CL_KJ','CD','CM', ...
    'SourceFlux','BoundaryResidual','KuttaResidual'});

fprintf('\nCONSTANT SOURCE + LINEAR VORTEX PANEL METHOD\n');
fprintf('NACA %s | %d panels | %d vortex nodes\n', ...
    name,geom.nPanels,geom.nNodes);
fprintf('Source matrix condition number       : %.4e\n', ...
    solution.conditionSourceMatrix);
fprintf('Scaled vortex matrix condition number: %.4e\n\n', ...
    solution.conditionVortexMatrixScaled);
disp(results);

%% Aerodynamic plots
figure('Color','w');
tiledlayout(2,1,'TileSpacing','compact','Padding','compact');

nexttile;
plot(AOA,solution.CL,'-o','LineWidth',1.4, ...
    'DisplayName','Pressure integration');
hold on;
plot(AOA,solution.CL_KJ,'--','LineWidth',1.2, ...
    'DisplayName','Kutta-Joukowski');
xlabel('\alpha [deg]'); ylabel('C_L');
title(sprintf('NACA %s: constant source + linear vortex',name));
legend('Location','best'); grid on; box on;

nexttile;
plot(AOA,solution.CM,'-o','LineWidth',1.4);
xlabel('\alpha [deg]'); ylabel('C_{m,c/4}');
grid on; box on;

if numel(AOA) == 1
    figure('Color','w');
    hold on;
    plot(geom.XC(geom.lowerPanels),solution.Cp(geom.lowerPanels,1), ...
        '-o','MarkerSize',3,'DisplayName','Lower surface');
    plot(geom.XC(geom.upperPanels),solution.Cp(geom.upperPanels,1), ...
        '-o','MarkerSize',3,'DisplayName','Upper surface');
    set(gca,'YDir','reverse');
    xlabel('x/c'); ylabel('C_p');
    title(sprintf('NACA %s, \\alpha = %.1f^\\circ',name,AOA));
    legend('Location','best'); grid on; box on;
end

