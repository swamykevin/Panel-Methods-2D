 %% =========================================================================
%  Source-Vortex Panel Method (SVPM) - Constant Strength Source + Overall Constant
%  Vortex Strength Distribution
%  Airfoil: NACA 4-Digit Series
% =========================================================================

clear; clc; close all;

%% =========================================================================
%  USER INPUTS
% =========================================================================

name      = '0025';         % NACA 4-digit designation
N         = 202;            % Number of boundary points (panels = N-1); use even number
AOA_init  = -8;             % Start angle of attack [deg]
AOA_final =  16;            % End angle of attack [deg]
AOA_delta =  1;             % AoA increment [deg]
U_inf     = 1;              % Freestream velocity (non-dimensional)

AOA   = AOA_init : AOA_delta : AOA_final;
nAOA  = numel(AOA);

%% =========================================================================
%  NACA 4-DIGIT GEOMETRY
%  Cosine-spaced chordwise distribution for leading-edge resolution.
% =========================================================================

n_half = round(N / 2);

M  = str2double(name(1)) / 100;
P  = str2double(name(2)) / 10;
T  = str2double(name(3:4)) / 100;

% NACA thickness polynomial (closed trailing edge)
a0 =  0.2969;
a1 = -0.1260;
a2 = -0.3516;
a3 =  0.2843;
a4 = -0.1036;

% Cosine-spaced x stations from LE to TE
beta_vec = linspace(0, pi, n_half)';
x = 0.5 * (1 - cos(beta_vec));          % [n_half x 1], x in [0, 1]

% Camber line and its slope
yc  = zeros(n_half, 1);
dyc = zeros(n_half, 1);

% Forward region: 0 <= x < P
fwd = x < P;
if P > 0
    yc(fwd)  = (M / P^2) * (2*P*x(fwd) - x(fwd).^2);
    dyc(fwd) = (2*M / P^2) * (P - x(fwd));
end

% Aft region: P <= x <= 1
aft = ~fwd;
yc(aft)  = (M / (1-P)^2) * (1 - 2*P + 2*P*x(aft) - x(aft).^2);
dyc(aft) = (2*M / (1-P)^2) * (P - x(aft));

theta = atan(dyc);      % Camber line inclination angle [rad]

% Thickness distribution
yt = 5*T * (a0*sqrt(x) + a1*x + a2*x.^2 + a3*x.^3 + a4*x.^4);

% Upper and lower surface Cartesian coordinates
xu = x - yt .* sin(theta);
yu = yc + yt .* cos(theta);
xl = x + yt .* sin(theta);
yl = yc - yt .* cos(theta);

%% =========================================================================
%  PANEL GEOMETRY SETUP
%  Clockwise ordering: lower surface TE->LE, then upper surface LE->TE.
% =========================================================================

if xu(1) == xl(1)
    xu = xu(2:end);
    yu = yu(2:end);
end

XB = [flipud(xl); xu];
YB = [flipud(yl); yu];

nPanels = numel(XB) - 1;

XC  = zeros(1, nPanels);
YC  = zeros(1, nPanels);
S   = zeros(1, nPanels);
phi = zeros(1, nPanels);

for k = 1 : nPanels
    XC(k)  = 0.5 * (XB(k) + XB(k+1));
    YC(k)  = 0.5 * (YB(k) + YB(k+1));
    dX     = XB(k+1) - XB(k);
    dY     = YB(k+1) - YB(k);
    S(k)   = sqrt(dX^2 + dY^2);
    phi(k) = atan2(dY, dX);            % panel inclination [rad]
end

% Outward-normal angle: beta_geom(k) = phi(k) + pi/2  (Anderson Eq. 3.27-3.28)
beta_geom = phi + pi/2;                % [rad], AoA-independent

% For geometry visualisation arrows only
delta_deg = beta_geom * 180/pi;

%% =========================================================================
%  GEOMETRY VISUALISATION
% =========================================================================

figure;
hold on; axis equal;
fill(XB, YB, [0.10 0.15 0.27], ...
    'EdgeColor', [0.18 0.25 0.40], 'LineWidth', 1.0);
normalLen = mean(S) * 3.5;
aLen  = normalLen * 0.25;
aHalf = 18;
for k = 1 : nPanels
    ang  = delta_deg(k);
    tipX = XC(k) + cosd(ang) * normalLen;
    tipY = YC(k) + sind(ang) * normalLen;
    plot([XC(k) tipX], [YC(k) tipY], 'Color', [0.94 0.62 0.15], 'LineWidth', 1.8);
    lX = tipX - cosd(ang + aHalf) * aLen;
    lY = tipY - sind(ang + aHalf) * aLen;
    rX = tipX - cosd(ang - aHalf) * aLen;
    rY = tipY - sind(ang - aHalf) * aLen;
    fill([tipX lX rX], [tipY lY rY], [0.94 0.62 0.15], 'EdgeColor', 'none');
end
plot(XC, YC, 'o', 'MarkerSize', 4, ...
    'MarkerFaceColor', [0.36 0.79 0.65], 'MarkerEdgeColor', [0.04 0.20 0.17]);
xlabel('x/c', 'FontSize', 14);
ylabel('y/c', 'FontSize', 14);
title(['NACA ' name '  —  Panel Geometry  (' num2str(nPanels) ' panels)'], 'FontSize', 16);
grid on; box on;

%% =========================================================================
%  INFLUENCE COEFFICIENT MATRICES  (CONSTANT SOURCE + CONSTANT VORTEX)
%
%  All geometry variables follow Anderson Ch.3 (Eqs. 3.25–3.34) exactly.
%  phi(k) = atan2(dY,dX)  is the angle from x-axis to the panel direction
%           (= Phi_j in Anderson, measured CCW from x-axis to panel bottom).
%
%  Geometry intermediates for control point i, panel j:
%    A  = -(xi-Xj)*cos(phi_j) - (yi-Yj)*sin(phi_j)   Anderson p.63
%    B  =  (xi-Xj)^2 + (yi-Yj)^2
%    C  =  sin(phi_i - phi_j)
%    D  =  (yi-Yj)*cos(phi_i) - (xi-Xj)*sin(phi_i)
%    E  =  sqrt(B - A^2)   [perpendicular distance from control pt to panel line]
%
%  Source normal-influence integral  I_{i,j}  (Anderson Eq. 3.32):
%    AN(i,j) = C/2 * ln((Sj^2+2A*Sj+B)/B)
%             + (D-A*C)/E * [atan2(Sj+A,E) - atan2(A,E)]
%
%  Source tangential-influence integral  J_{i,j}  (Anderson Eq. 3.34):
%    AT(i,j) = (D-A*C)/(2E) * ln((Sj^2+2A*Sj+B)/B)
%             - C * [atan2(Sj+A,E) - atan2(A,E)]
%
%  Self-influence analytic limits (i == j):
%    AN(i,i) = pi   [gives 1/2 after 1/(2pi) scaling — Anderson p.59 lambda_i/2 term]
%    AT(i,i) = 0    [source panel exerts no tangential velocity on itself]
%
%  Vortex duality (constant gamma equivalent):
%    BN(i,j) = -AT(i,j)    [vortex normal   = negative source tangential]
%    BT(i,j) =  AN(i,j)    [vortex tangential = source normal]
%    BN(i,i) =  0
%    BT(i,i) =  pi
% =========================================================================

AN = zeros(nPanels);
AT = zeros(nPanels);
BN = zeros(nPanels);
BT = zeros(nPanels);

for i = 1 : nPanels
    xi = XC(i);
    yi = YC(i);

    for j = 1 : nPanels

        if i == j
            AN(i,j) =  pi;
            AT(i,j) =  0;
            BN(i,j) =  0;
            BT(i,j) =  pi;

        else

            Xj = XB(j);
            Yj = YB(j);
            Sj = S(j);

            A  = -(xi - Xj)*cos(phi(j)) - (yi - Yj)*sin(phi(j));
            B  =  (xi - Xj)^2 + (yi - Yj)^2;
            C  =   sin(phi(i) - phi(j));
            D  =  (yi - Yj)*cos(phi(i)) - (xi - Xj)*sin(phi(i));
            E  =   sqrt(max(B - A^2, 0));

            Ln = log((Sj^2 + 2*A*Sj + B) / B);
            Th = atan2(Sj + A, E) - atan2(A, E);

            AN(i,j) =  C/2 * Ln + (D - A*C)/E * Th;
            AT(i,j) =  (D - A*C)/(2*E) * Ln - C * Th;

            BN(i,j) = -AT(i,j);
            BT(i,j) =  AN(i,j);
        end
    end
end

%% =========================================================================
%  GLOBAL SYSTEM MATRIX ASSEMBLY
%
%  Unknowns: X = [sigma_1, ..., sigma_n, gamma]'   (n+1 unknowns)
%
%  Flow tangency BC at control point i (Anderson Eq. 3.20 extended to SVPM):
%    sum_j [ sigma_j * AN(i,j)/(2pi) ] + gamma * [sum_j BN(i,j)]/(2pi)
%    = -U_inf * cos(beta_i)
%
%  Written as A_sys * X = RHS:
%    Row i:    A_sys(i, 1:n)   = AN(i,:) / (2*pi)     [source normal block]
%              A_sys(i, n+1)   = sum(BN(i,:)) / (2*pi) [vortex normal column]
%              RHS(i)          = -U_inf * cos(beta_i)
%
%  Kutta condition (Anderson Eq. 3.50 / tangential Kutta):
%    Vt(panel 1) + Vt(panel N) = 0
%    Expanding both tangential velocity expressions:
%      [sum_j sigma_j*AT(1,j) + sum_j sigma_j*AT(N,j)] / (2pi)
%    + gamma * [VOR_T(1) + VOR_T(N)]
%    = -(U_inf*sin(beta_1) + U_inf*sin(beta_N))
% =========================================================================

nUnk = nPanels + 1;

SRC_N = AN / (2*pi);
SRC_T = AT / (2*pi);

VOR_N = sum(BN, 2) / (2*pi);   % [nPanels x 1] — vortex normal column
VOR_T = sum(BT, 2) / (2*pi);   % [nPanels x 1] — vortex tangential column

% System matrix
A_sys = zeros(nPanels + 1, nUnk);
A_sys(1:nPanels, 1:nPanels)   = SRC_N;
A_sys(1:nPanels, nPanels + 1) = VOR_N;

% Kutta condition row
kRow = nPanels + 1;
A_sys(kRow, 1:nPanels)   = SRC_T(1,:) + SRC_T(nPanels,:);  
A_sys(kRow, nPanels + 1) = VOR_T(1)   + VOR_T(nPanels);    

%% =========================================================================
%  SOLVE PER ANGLE OF ATTACK
% =========================================================================

CL_arr = zeros(1, nAOA);
CL_KJ  = zeros(1, nAOA);
CD_arr = zeros(1, nAOA);
CM_arr = zeros(1, nAOA);
Cp_all = zeros(nPanels, nAOA);

for i = 1 : nAOA

    AoA_rad = AOA(i) * pi / 180;

    % Effective normal-to-panel angle of the freestream at this AoA
    % beta_i(k) = (phi(k) + pi/2) - AoA_rad   [Anderson: beta = Phi_i + pi/2 - alpha]
    beta_i = beta_geom - AoA_rad;          % [1 x nPanels]

    % RHS: flow-tangency BC  (Anderson Eq. 3.19 / 3.20)
    RHS = zeros(nPanels + 1, 1);
    for k = 1 : nPanels
        RHS(k) = -U_inf * cos(beta_i(k));
    end
    % Kutta row RHS: -(Vinf*sin(beta_1) + Vinf*sin(beta_N))
    RHS(kRow) = -(U_inf * sin(beta_i(1)) + U_inf * sin(beta_i(nPanels)));

    % Solve
    X_sol = A_sys \ RHS;

    sigma = X_sol(1:nPanels);       % source strengths [nPanels x 1]
    gamma = X_sol(nPanels + 1);     % constant vortex strength [scalar]

    % Tangential surface velocity at each control point (Anderson Eq. 3.23 + vortex)
    Vt = U_inf * sin(beta_i) + (SRC_T * sigma)' + gamma * VOR_T';

    % Pressure coefficient  Cp = 1 - (Vt/Vinf)^2
    Cp = 1 - (Vt / U_inf).^2;
    Cp_all(:, i) = Cp';

    % Force coefficients by pressure integration over panels
    % Normal force (perpendicular to chord): n_y component = sin(beta_geom) = cos(phi)
    % Axial force  (along chord):            n_x component = cos(beta_geom) = -sin(phi)
    % dCN = -Cp * n_y * ds,  dCA = -Cp * n_x * ds
    CN_panel = -Cp .* S .* sin(beta_geom);
    CA_panel = -Cp .* S .* cos(beta_geom);

    CL_arr(i) =  sum(CN_panel) * cos(AoA_rad) - sum(CA_panel) * sin(AoA_rad);
    CD_arr(i) =  sum(CN_panel) * sin(AoA_rad) + sum(CA_panel) * cos(AoA_rad);

    % Pitching moment about quarter-chord
    CM_arr(i) = sum(-Cp .* (XC - 0.25) .* S .* sin(beta_geom)) ...
              + sum(-Cp .*  YC          .* S .* cos(beta_geom));

    % Closure check: sum of (source strength * panel length) must be ~0 for closed body
    % (Anderson Eq. 3.24)
    Sigma_total = sigma' * S';
    
    % Kutta-Joukowski CL cross-check
    % gamma is vortex strength per unit length; total circulation = gamma * sum(S)
    % (Anderson Eq. 3.51 with constant gamma: Gamma = gamma * sum_j S_j)
    Gamma_total = gamma * sum(S);          
    CL_KJ(i)   = 2 * Gamma_total / U_inf;

    fprintf('  α = %5.1f° | Cl = %7.4f | Cl_KJ = %7.4f | Cd = %7.5f | Cm = %7.5f\n', ...
        AOA(i), CL_arr(i), CL_KJ(i), CD_arr(i), CM_arr(i));

end

%% =========================================================================
%  RESULTS VISUALISATION
% =========================================================================

% Cp distribution (single AoA only)
if nAOA == 1
    nHalf = floor(nPanels / 2);
    figure;
    hold on;
    plot(XC(nHalf+1:end), Cp_all(nHalf+1:end, 1), '.', 'MarkerSize', 10, 'DisplayName', 'Upper surface');
    plot(XC(1:nHalf),     Cp_all(1:nHalf,     1), '.', 'MarkerSize', 10, 'DisplayName', 'Lower surface');
    set(gca, 'YDir', 'reverse');
    xlabel('Chord Length');  ylabel('Pressure Coefficient');
    title(['NACA ' name ' — C_p Distribution, alpha = ' num2str(AOA) ' deg']);
    legend('Location', 'best');
    grid on; grid minor; box on;
end

% Polars (AoA sweep only)
if nAOA > 1

    figure;
    plot(AOA, CL_arr, '--o', 'LineWidth', 1.5, 'DisplayName', 'Pressure integration');
    hold on;
    plot(AOA, CL_KJ,  ':s', 'LineWidth', 1.5, 'DisplayName', 'Kutta-Joukowski');
    xlabel('Angle of Attack [deg]');
    ylabel('Lift Coefficient [-]');
    title(['NACA ' name ' — Lift Curve']);
    legend('Location', 'best');
    grid on; grid minor; box on;

    figure;
    plot(AOA, CD_arr, '--o', 'LineWidth', 1.5);
    xlabel('Angle of Attack [deg]');
    ylabel('Drag Coefficient [-]');
    title(['NACA ' name ' — Drag Polar']);
    grid on; grid minor; box on;

    figure;
    plot(AOA, CM_arr, '--o', 'LineWidth', 1.5);
    xlabel('Angle of Attack [deg]');
    ylabel('Pitching Moment Coefficient [-]');
    title(['NACA ' name ' — Pitching Moment']);
    grid on; grid minor; box on;

end