function influence = buildInfluenceMatrices(geom,nQuadrature)
%BUILDINFLUENCEMATRICES Assemble physically scaled source/vortex matrices.
%   Constant-source matrices have N columns. Linear-vortex matrices have
%   N+1 columns because adjacent panels share nodal vortex strengths.
%
%   Positive gamma denotes clockwise circulation. All returned matrices
%   include the physical 1/(2*pi) kernel factor.

    if nargin < 2
        nQuadrature = 32;
    end
    validateattributes(nQuadrature,{'numeric'}, ...
        {'scalar','integer','>=',8},mfilename,'nQuadrature');

    n = geom.nPanels;
    nNodes = geom.nNodes;

    sourceNormal = zeros(n,n);
    sourceTangential = zeros(n,n);
    linearVortexNormal = zeros(n,nNodes);
    linearVortexTangential = zeros(n,nNodes);

    [gaussPoint,gaussWeight] = gaussLegendreRule(nQuadrature);
    distanceFloor = (1e-14*geom.chord)^2;

    for i = 1:n
        for j = 1:n
            if i == j
                % Exterior-side analytic limits at panel midpoint.
                sourceNormal(i,j) = 0.5;
                sourceTangential(i,j) = 0.0;

                linearVortexNormal(i,j) = ...
                    linearVortexNormal(i,j)-1/(2*pi);
                linearVortexNormal(i,j+1) = ...
                    linearVortexNormal(i,j+1)+1/(2*pi);

                linearVortexTangential(i,j) = ...
                    linearVortexTangential(i,j)+0.25;
                linearVortexTangential(i,j+1) = ...
                    linearVortexTangential(i,j+1)+0.25;
            else
                sj = 0.5*geom.S(j)*(gaussPoint+1);
                wj = 0.5*geom.S(j)*gaussWeight;

                xq = geom.XB(j)+sj*geom.tx(j);
                yq = geom.YB(j)+sj*geom.ty(j);
                rx = geom.XC(i)-xq;
                ry = geom.YC(i)-yq;
                r2 = max(rx.^2+ry.^2,distanceFloor);

                sourceKernelNormal = ...
                    (rx*geom.nx(i)+ry*geom.ny(i))./(2*pi*r2);
                sourceKernelTangential = ...
                    (rx*geom.tx(i)+ry*geom.ty(i))./(2*pi*r2);

                % Clockwise point-vortex kernel: (v_x,v_y)=(r_y,-r_x)/(2*pi*r^2).
                vortexKernelNormal = ...
                    (ry*geom.nx(i)-rx*geom.ny(i))./(2*pi*r2);
                vortexKernelTangential = ...
                    (ry*geom.tx(i)-rx*geom.ty(i))./(2*pi*r2);

                shape1 = 1-sj/geom.S(j);
                shape2 = sj/geom.S(j);

                sourceNormal(i,j) = sum(wj.*sourceKernelNormal);
                sourceTangential(i,j) = sum(wj.*sourceKernelTangential);

                linearVortexNormal(i,j) = linearVortexNormal(i,j)+ ...
                    sum(wj.*shape1.*vortexKernelNormal);
                linearVortexNormal(i,j+1) = linearVortexNormal(i,j+1)+ ...
                    sum(wj.*shape2.*vortexKernelNormal);

                linearVortexTangential(i,j) = ...
                    linearVortexTangential(i,j)+ ...
                    sum(wj.*shape1.*vortexKernelTangential);
                linearVortexTangential(i,j+1) = ...
                    linearVortexTangential(i,j+1)+ ...
                    sum(wj.*shape2.*vortexKernelTangential);
            end
        end
    end

    % Source/vortex duality for a constant clockwise vortex sheet.
    constantVortexNormal = -sum(sourceTangential,2);
    constantVortexTangential = sum(sourceNormal,2);

    unitNodalVortex = ones(nNodes,1);
    dualityNormalError = max(abs( ...
        linearVortexNormal*unitNodalVortex-constantVortexNormal));
    dualityTangentialError = max(abs( ...
        linearVortexTangential*unitNodalVortex-constantVortexTangential));

    influence.sourceNormal = sourceNormal;
    influence.sourceTangential = sourceTangential;
    influence.linearVortexNormal = linearVortexNormal;
    influence.linearVortexTangential = linearVortexTangential;
    influence.constantVortexNormal = constantVortexNormal;
    influence.constantVortexTangential = constantVortexTangential;
    influence.dualityNormalError = dualityNormalError;
    influence.dualityTangentialError = dualityTangentialError;
    influence.nQuadrature = nQuadrature;
end

function [x,w] = gaussLegendreRule(order)
%GAUSSLEGENDRERULE Golub-Welsch rule on [-1,1].
    k = (1:order-1)';
    offDiagonal = k./sqrt(4*k.^2-1);
    jacobi = diag(offDiagonal,1)+diag(offDiagonal,-1);
    [eigenvector,eigenvalue] = eig(jacobi);
    [x,index] = sort(diag(eigenvalue));
    w = 2*(eigenvector(1,index)').^2;
end

