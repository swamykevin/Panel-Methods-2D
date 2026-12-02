function result = solveConstantSourceLinearVortex(geom,influence,aoaDeg,Uinf)
%SOLVECONSTANTSOURCELINEARVORTEX Constant-source + linear-vortex solver.
%   The formulation is a well-posed particular/homogeneous decomposition:
%
%   1) constant sources alone satisfy the freestream no-penetration RHS;
%   2) a linear nodal vortex sheet adds a zero-normal circulation mode;
%   3) total trailing-edge tangential velocity satisfies the Kutta condition.

    validateattributes(Uinf,{'numeric'},{'scalar','positive'},mfilename,'Uinf');
    aoaDeg = aoaDeg(:)';
    nCases = numel(aoaDeg);
    n = geom.nPanels;

    SN = influence.sourceNormal;
    ST = influence.sourceTangential;
    VN = influence.linearVortexNormal;
    VT = influence.linearVortexTangential;

    freestreamX = Uinf*cosd(aoaDeg);
    freestreamY = Uinf*sind(aoaDeg);
    freestreamNormal = geom.nx*freestreamX+geom.ny*freestreamY;
    freestreamTangential = geom.tx*freestreamX+geom.ty*freestreamY;

    % N constant-source strengths for each AoA.
    sigma = SN\(-freestreamNormal);
    baseTangentialVelocity = freestreamTangential+ST*sigma;

    % N zero-normal vortex equations + one total-flow Kutta equation.
    vortexSystem = [VN;VT(1,:)+VT(end,:)];
    vortexRHS = [zeros(n,nCases); ...
        -(baseTangentialVelocity(1,:)+baseTangentialVelocity(end,:))];

    % Row scaling changes conditioning, not the physical equations.
    rowNorm = sqrt(sum(vortexSystem.^2,2));
    rowScale = 1./max(rowNorm,eps);
    scaledSystem = bsxfun(@times,vortexSystem,rowScale);
    scaledRHS = bsxfun(@times,vortexRHS,rowScale);

    gammaNode = scaledSystem\scaledRHS;

    tangentialVelocity = baseTangentialVelocity+VT*gammaNode;
    Cp = 1-(tangentialVelocity/Uinf).^2;

    gammaPanelMean = 0.5*(gammaNode(1:end-1,:)+gammaNode(2:end,:));
    circulation = geom.S'*gammaPanelMean;

    result = postprocessPanelSolution( ...
        geom,aoaDeg,Uinf,Cp,tangentialVelocity,circulation);

    fullBoundaryResidual = freestreamNormal+SN*sigma+VN*gammaNode;
    sourceResidual = freestreamNormal+SN*sigma;
    vortexResidual = VN*gammaNode;

    result.method = 'Constant source + linear vortex';
    result.sigma = sigma;
    result.gammaNode = gammaNode;
    result.gammaPanelMean = gammaPanelMean;
    result.sourceFlux = geom.S'*sigma;
    result.maxSourceResidual = max(abs(sourceResidual),[],1);
    result.maxVortexNormalResidual = max(abs(vortexResidual),[],1);
    result.maxBoundaryResidual = max(abs(fullBoundaryResidual),[],1);
    result.kuttaResidual = ...
        tangentialVelocity(1,:)+tangentialVelocity(end,:);
    result.conditionSourceMatrix = cond(SN);
    result.conditionVortexMatrixRaw = cond(vortexSystem);
    result.conditionVortexMatrixScaled = cond(scaledSystem);
end

