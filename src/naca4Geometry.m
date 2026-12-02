function geom = naca4Geometry(code,nPanels)
%NACA4GEOMETRY Generate a closed-TE, clockwise NACA four-digit boundary.
%   GEOM = NACA4GEOMETRY(CODE,NPANELS) returns NPANELS+1 boundary nodes.
%   Node 1 is the lower trailing edge and node NPANELS+1 is the upper
%   trailing edge. Their coordinates coincide, but the nodal vortex
%   strengths remain algebraically independent.

    if isstring(code)
        code = char(code);
    end
    if ~ischar(code) || numel(code) ~= 4 || any(~isstrprop(code,'digit'))
        error('code must be a four-character NACA designation, e.g. ''0012''.');
    end
    validateattributes(nPanels,{'numeric'}, ...
        {'scalar','integer','positive','>=',20},mfilename,'nPanels');
    if mod(nPanels,2) ~= 0
        error('nPanels must be even so both airfoil surfaces have equal resolution.');
    end

    m = str2double(code(1))/100;
    p = str2double(code(2))/10;
    t = str2double(code(3:4))/100;

    if m > 0 && (p <= 0 || p >= 1)
        error('A cambered NACA four-digit airfoil requires 0 < p < 1.');
    end

    nHalf = nPanels/2;
    theta = linspace(0,pi,nHalf+1)';
    x = 0.5*(1-cos(theta));

    yc = zeros(size(x));
    dycdx = zeros(size(x));

    if m > 0
        forward = x < p;
        aft = ~forward;

        yc(forward) = m/p^2*(2*p*x(forward)-x(forward).^2);
        dycdx(forward) = 2*m/p^2*(p-x(forward));

        yc(aft) = m/(1-p)^2*((1-2*p)+2*p*x(aft)-x(aft).^2);
        dycdx(aft) = 2*m/(1-p)^2*(p-x(aft));
    end

    % Closed trailing-edge thickness coefficient.
    yt = 5*t*(0.2969*sqrt(x)-0.1260*x-0.3516*x.^2+ ...
              0.2843*x.^3-0.1036*x.^4);
    camberAngle = atan(dycdx);

    xu = x-yt.*sin(camberAngle);
    yu = yc+yt.*cos(camberAngle);
    xl = x+yt.*sin(camberAngle);
    yl = yc-yt.*cos(camberAngle);

    % Clockwise chain: lower TE -> LE -> upper TE.
    XB = [flipud(xl);xu(2:end)];
    YB = [flipud(yl);yu(2:end)];

    signedArea = 0.5*sum(XB(1:end-1).*YB(2:end)- ...
                         XB(2:end).*YB(1:end-1));
    if signedArea > 0
        XB = flipud(XB);
        YB = flipud(YB);
    end

    dX = diff(XB);
    dY = diff(YB);
    S = hypot(dX,dY);
    phi = atan2(dY,dX);

    XC = 0.5*(XB(1:end-1)+XB(2:end));
    YC = 0.5*(YB(1:end-1)+YB(2:end));

    tx = cos(phi);
    ty = sin(phi);
    nx = -sin(phi);  % Outward normal for clockwise ordering
    ny =  cos(phi);

    chord = 1.0;     % Analytical NACA construction uses a unit chord.
    teGap = hypot(XB(end)-XB(1),YB(end)-YB(1));
    if teGap > 1e-10*chord
        error('Generated trailing edge is not closed: TE gap/c = %.3e.',teGap/chord);
    end

    geom.code = code;
    geom.nPanels = nPanels;
    geom.nNodes = nPanels+1;
    geom.nHalf = nHalf;
    geom.XB = XB;
    geom.YB = YB;
    geom.XC = XC;
    geom.YC = YC;
    geom.S = S;
    geom.phi = phi;
    geom.tx = tx;
    geom.ty = ty;
    geom.nx = nx;
    geom.ny = ny;
    geom.betaGeom = phi+pi/2;
    geom.chord = chord;
    geom.xQuarterChord = 0.25*chord;
    geom.lowerPanels = (1:nHalf)';
    geom.upperPanels = (nHalf+1:nPanels)';
    geom.lowerNodes = (1:nHalf+1)';
    geom.upperNodes = (nHalf+1:nPanels+1)';
    geom.sNode = [0;cumsum(S)];
    geom.sPanel = 0.5*(geom.sNode(1:end-1)+geom.sNode(2:end));
end

