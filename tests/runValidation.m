%% RUNVALIDATION Numerical consistency tests for both panel methods.

clear; clc;

testDirectory = fileparts(mfilename('fullpath'));
packageRoot = fileparts(testDirectory);
addpath(fullfile(packageRoot,'src'));

geom = naca4Geometry('0012',80);
influence = buildInfluenceMatrices(geom,24);

cslv = solveConstantSourceLinearVortex(geom,influence,0,1.0);
hess = solveHessSmith(geom,influence,0,1.0);

lowerCpCSLV = cslv.Cp(geom.lowerPanels,1);
upperCpCSLV = flipud(cslv.Cp(geom.upperPanels,1));
lowerCpHess = hess.Cp(geom.lowerPanels,1);
upperCpHess = flipud(hess.Cp(geom.upperPanels,1));

symmetryErrorCSLV = max(abs(lowerCpCSLV-upperCpCSLV));
symmetryErrorHess = max(abs(lowerCpHess-upperCpHess));

assert(influence.dualityNormalError < 1e-11, ...
    'Constant-vortex normal duality check failed.');
assert(influence.dualityTangentialError < 1e-11, ...
    'Constant-vortex tangential duality check failed.');
assert(cslv.maxBoundaryResidual < 1e-10, ...
    'CS-LVPM no-penetration residual is too large.');
assert(hess.maxBoundaryResidual < 1e-10, ...
    'Hess-Smith no-penetration residual is too large.');
assert(abs(cslv.kuttaResidual) < 1e-10, ...
    'CS-LVPM Kutta residual is too large.');
assert(abs(hess.kuttaResidual) < 1e-10, ...
    'Hess-Smith Kutta residual is too large.');
assert(symmetryErrorCSLV < 1e-10, ...
    'CS-LVPM failed the NACA 0012 zero-AoA symmetry check.');
assert(symmetryErrorHess < 1e-10, ...
    'Hess-Smith failed the NACA 0012 zero-AoA symmetry check.');
assert(abs(cslv.CL) < 1e-10 && abs(hess.CL) < 1e-10, ...
    'A symmetric airfoil at zero AoA should have zero lift.');
assert(all(isfinite(cslv.Cp(:))) && all(isfinite(hess.Cp(:))), ...
    'A solver returned a non-finite pressure coefficient.');

fprintf('\nAll validation tests passed.\n');
fprintf('  CS-LVPM symmetry error    : %.3e\n',symmetryErrorCSLV);
fprintf('  Hess-Smith symmetry error : %.3e\n',symmetryErrorHess);
fprintf('  CS-LVPM boundary residual : %.3e\n',cslv.maxBoundaryResidual);
fprintf('  Hess boundary residual    : %.3e\n',hess.maxBoundaryResidual);
fprintf('  Source/vortex duality     : %.3e / %.3e\n\n', ...
    influence.dualityNormalError,influence.dualityTangentialError);

