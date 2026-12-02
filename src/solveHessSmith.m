function result = solveHessSmith(geom,influence,aoaDeg,Uinf)
%SOLVEHESSSMITH Hess-Smith constant-source/global-vortex formulation.
%   Unknowns are N independent constant-source strengths and one global
%   constant clockwise vortex-sheet strength.

    validateattributes(Uinf,{'numeric'},{'scalar','positive'},mfilename,'Uinf');
    aoaDeg = aoaDeg(:)';
    nCases = numel(aoaDeg);
    n = geom.nPanels;

    SN = influence.sourceNormal;
    ST = influence.sourceTangential;
    VNglobal = influence.constantVortexNormal;
    VTglobal = influence.constantVortexTangential;

    freestreamX = Uinf*cosd(aoaDeg);
    freestreamY = Uinf*sind(aoaDeg);
    freestreamNormal = geom.nx*freestreamX+geom.ny*freestreamY;
    freestreamTangential = geom.tx*freestreamX+geom.ty*freestreamY;

    systemMatrix = zeros(n+1,n+1);
    systemMatrix(1:n,1:n) = SN;
    systemMatrix(1:n,end) = VNglobal;
    systemMatrix(end,1:n) = ST(1,:)+ST(end,:);
    systemMatrix(end,end) = VTglobal(1)+VTglobal(end);

    rhs = [-freestreamNormal; ...
        -(freestreamTangential(1,:)+freestreamTangential(end,:))];

    rowNorm = sqrt(sum(systemMatrix.^2,2));
    rowScale = 1./max(rowNorm,eps);
    scaledSystem = bsxfun(@times,systemMatrix,rowScale);
    scaledRHS = bsxfun(@times,rhs,rowScale);

    solution = scaledSystem\scaledRHS;
    sigma = solution(1:n,:);
    gammaGlobal = solution(end,:);

    tangentialVelocity = freestreamTangential+ST*sigma+ ...
        VTglobal*gammaGlobal;
    Cp = 1-(tangentialVelocity/Uinf).^2;
    circulation = sum(geom.S)*gammaGlobal;

    result = postprocessPanelSolution( ...
        geom,aoaDeg,Uinf,Cp,tangentialVelocity,circulation);

    boundaryResidual = freestreamNormal+SN*sigma+ ...
        VNglobal*gammaGlobal;

    result.method = 'Hess-Smith';
    result.sigma = sigma;
    result.gammaGlobal = gammaGlobal;
    result.sourceFlux = geom.S'*sigma;
    result.maxBoundaryResidual = max(abs(boundaryResidual),[],1);
    result.kuttaResidual = ...
        tangentialVelocity(1,:)+tangentialVelocity(end,:);
    result.conditionMatrixRaw = cond(systemMatrix);
    result.conditionMatrixScaled = cond(scaledSystem);
end

