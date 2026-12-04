clear; close all; clc;

%%% Two skates: rigid object (m, I_G) on a frictionless plane, no gravity.
%%% Skate A at body coords (dAx, dAy) from G, at angle thetaA to the body x-axis.
%%% Skate B at body coords (dBx, dBy) from G, at angle thetaB to the body x-axis.
%%% Run deriveTwoSkates.m first if twoSkatesAb.m is missing.
%%%
%%% Simple reasoning (part d): vA, vB must be along the skates, so the
%%% instantaneous centre C is where the two skate normals meet. C is fixed
%%% in the body and has zero velocity, so it is fixed in space too: the body
%%% spins about C. No force does work, so KE = 1/2 I_C w^2 is constant and
%%% w is constant. (Parallel skates: C at infinity -> straight-line glide.)

saveFigs = false;               % true -> write PNGs to imgs
imgDir = 'imgs';

% System Params (uniform elliptical plate, semi-axes a, b)
p.a = 1.4;
p.b = 0.6;
p.m = 1;
p.I = p.m * (p.a^2 + p.b^2) / 4;
p.dAx = -0.5;  p.dAy = 0.2;   p.thetaA = deg2rad(0);
p.dBx = 0.4;   p.dBy = -0.25; p.thetaB = deg2rad(90);

m = p.m; I = p.I;
dA = [p.dAx; p.dAy]; thetaA = p.thetaA;
dB = [p.dBx; p.dBy]; thetaB = p.thetaB;

% ICs
xG0 = 0;
yG0 = 0;
theta0 = 0;
thetadot0 = 1;                  % spin rate (used if C is finite)
vTrans0 = 1;                    % glide speed (used if skates are parallel)

R = @(th) [cos(th) -sin(th); sin(th) cos(th)];
rG0 = [xG0; yG0];

% Instantaneous centre C (body frame): dA + s nA = dB + u nB
nAbody = [-sin(thetaA); cos(thetaA)];
nBbody = [-sin(thetaB); cos(thetaB)];
M = [nAbody, -nBbody];
parallelSkates = abs(det(M)) < 1e-9;

if ~parallelSkates
    su = M \ (dB - dA);
    rC_Gbody = dA + su(1) * nAbody;
    rC = rG0 + R(theta0) * rC_Gbody;                 % fixed in space
    vG0 = thetadot0 * [-(rG0(2) - rC(2)); rG0(1) - rC(1)];   % w k x (rG - rC)
else
    thetadot0 = 0;
    vG0 = vTrans0 * R(theta0) * [cos(thetaA); sin(thetaA)];
end

z0 = [xG0; yG0; theta0; vG0; thetadot0];

% Time Params
t0 = 0;
tf = 15;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 1;

% Solve ODE
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
sol = ode45(@(t, z) twoSkatesRHS(t, z, p), tspan, z0, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zarray = deval(sol, tarray);

xGarray = zarray(1, :);
yGarray = zarray(2, :);
tharray = zarray(3, :);
vxGarray = zarray(4, :);
vyGarray = zarray(5, :);
thdarray = zarray(6, :);

% Skate points and their velocities
xAarray = xGarray + dA(1) * cos(tharray) - dA(2) * sin(tharray);
yAarray = yGarray + dA(1) * sin(tharray) + dA(2) * cos(tharray);
xBarray = xGarray + dB(1) * cos(tharray) - dB(2) * sin(tharray);
yBarray = yGarray + dB(1) * sin(tharray) + dB(2) * cos(tharray);
vxAarray = vxGarray - thdarray .* (yAarray - yGarray);
vyAarray = vyGarray + thdarray .* (xAarray - xGarray);
vxBarray = vxGarray - thdarray .* (yBarray - yGarray);
vyBarray = vyGarray + thdarray .* (xBarray - xGarray);

% Constraint errors: vA . nA, vB . nB (should stay 0)
CAerr = -vxAarray .* sin(tharray + thetaA) + vyAarray .* cos(tharray + thetaA);
CBerr = -vxBarray .* sin(tharray + thetaB) + vyBarray .* cos(tharray + thetaB);

% Energy (no forces do work, should be constant)
TE = 0.5 * m * (vxGarray.^2 + vyGarray.^2) + 0.5 * I * thdarray.^2;

% Skate normal forces
NAarray = zeros(size(tarray));
NBarray = zeros(size(tarray));
for n = 1:numel(tarray)
    [A, b] = twoSkatesAb(tharray(n), vxGarray(n), vyGarray(n), thdarray(n), m, I, ...
                         dA(1), dA(2), thetaA, dB(1), dB(2), thetaB);
    u = A \ b;
    NAarray(n) = u(4);
    NBarray(n) = u(5);
end

% Simple-reasoning solution: rotation about fixed C at constant rate
% (or straight-line glide at constant velocity for parallel skates)
thSimple = theta0 + thetadot0 * tarray;
if ~parallelSkates
    rel0 = rG0 - rC;
    xGSimple = rC(1) + cos(thetadot0 * tarray) * rel0(1) - sin(thetadot0 * tarray) * rel0(2);
    yGSimple = rC(2) + sin(thetadot0 * tarray) * rel0(1) + cos(thetadot0 * tarray) * rel0(2);
else
    xGSimple = xG0 + vG0(1) * tarray;
    yGSimple = yG0 + vG0(2) * tarray;
end
errG  = hypot(xGarray - xGSimple, yGarray - yGSimple);
errTh = abs(tharray - thSimple);

fprintf('max |vA . nA|: %.2e, max |vB . nB|: %.2e\n', max(abs(CAerr)), max(abs(CBerr)));
fprintf('max energy drift: %.2e\n', max(abs(TE - TE(1))));
fprintf('max |thdot - thdot0|: %.2e\n', max(abs(thdarray - thetadot0)));
fprintf('max |rG_DAE - rG_simple|: %.2e, max |th_DAE - th_simple|: %.2e\n', max(errG), max(errTh));
if ~parallelSkates
    fprintf('C = (%.4f, %.4f), |rG - rC| = %.4f\n', rC(1), rC(2), norm(rel0));
end

% Axis limits for the plots / animation
allx = [xGarray xAarray xBarray];
ally = [yGarray yAarray yBarray];
lim = [min(allx) max(allx) min(ally) max(ally)] + [-1 1 -1 1] * 1.2 * p.a;

% Plot: trajectories, DAE vs simple reasoning
figure('Name', 'Trajectory', 'Position', [100 100 560 520])
plot(xGSimple, yGSimple, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(xGarray, yGarray, 'b-', 'LineWidth', 0.8);
plot(xAarray, yAarray, 'r-', 'LineWidth', 0.8);
plot(xBarray, yBarray, 'g-', 'LineWidth', 0.8);
legendText = {'G (simple)', 'G (DAE)', 'A', 'B'};
if ~parallelSkates
    plot(rC(1), rC(2), 'kx', 'MarkerSize', 12, 'LineWidth', 2);
    legendText{end+1} = 'C';
end
legend(legendText, 'Location', 'southoutside', 'Orientation', 'horizontal');
xlabel('x (m)');
ylabel('y (m)');
title(sprintf('Paths of G, A, B, t \\in [0, %g]', tf));
grid on;
axis equal;
axis(lim);
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'twoSkates_trajectory.png'), 'Resolution', 200); end

% Plot: DAE vs simple reasoning
figure('Name', 'DAE vs Simple', 'Position', [100 100 700 350])
semilogy(tarray, errG + eps, 'b-'); hold on;
semilogy(tarray, errTh + eps, 'r-');
legend('|r_G^{DAE} - r_G^{simple}|', '|\theta^{DAE} - \theta^{simple}|', 'Location', 'southeast');
xlabel('t (s)');
ylabel('error');
title('DAE vs rotation about fixed C');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'twoSkates_vsSimple.png'), 'Resolution', 200); end

% Plot: checks + skate forces
figure('Name', 'Checks', 'Position', [100 100 700 650])
subplot(3, 1, 1)
semilogy(tarray, abs(CAerr) + eps, 'r-'); hold on;
semilogy(tarray, abs(CBerr) + eps, 'g-');
legend('|v_A \cdot n_A|', '|v_B \cdot n_B|', 'Location', 'southeast');
ylabel('(m/s)');
title('Constraint drift');
grid on;
subplot(3, 1, 2)
plot(tarray, TE - TE(1), 'k-');
ylabel('E(t) - E(0)');
title('Total energy drift');
grid on;
subplot(3, 1, 3)
plot(tarray, NAarray, 'r-'); hold on;
plot(tarray, NBarray, 'g-');
legend('N_A', 'N_B', 'Location', 'southeast');
xlabel('t (s)');
ylabel('N (N)');
title('Skate normal forces');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'twoSkates_checks.png'), 'Resolution', 200); end

% Plot: strobe of the body every 0.5 s over the first 3 s
figure('Name', 'Strobe', 'Position', [100 100 560 520])
plot(xGarray, yGarray, 'k:'); hold on;
idx = find(tarray <= 3);
idx = idx(1:round(0.5 / (tarray(2) - tarray(1))):end);
cols = parula(numel(idx));
for k = 1:numel(idx)
    n = idx(k);
    [bx, by] = bodyOutline(xGarray(n), yGarray(n), tharray(n), p.a, p.b);
    [ax, ay] = skateSegment(xAarray(n), yAarray(n), tharray(n) + thetaA, 0.25);
    [cx, cy] = skateSegment(xBarray(n), yBarray(n), tharray(n) + thetaB, 0.25);
    plot(bx, by, '-', 'Color', cols(k, :), 'LineWidth', 1);
    plot(ax, ay, '-', 'Color', cols(k, :), 'LineWidth', 4);
    plot(cx, cy, '-', 'Color', cols(k, :), 'LineWidth', 4);
end
if ~parallelSkates
    plot(rC(1), rC(2), 'kx', 'MarkerSize', 12, 'LineWidth', 2);
end
colormap(parula); cb = colorbar; caxis([0 tarray(idx(end))]); cb.Label.String = 't (s)';
xlabel('x (m)');
ylabel('y (m)');
title('Body and skates every 0.5 s (C marked x)');
grid on;
axis equal;
axis(lim);
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'twoSkates_strobe.png'), 'Resolution', 200); end

% Animation
figure('Name', 'Animation');

[bx, by] = bodyOutline(xGarray(1), yGarray(1), tharray(1), p.a, p.b);
[ax, ay] = skateSegment(xAarray(1), yAarray(1), tharray(1) + thetaA, 0.25);
[cx, cy] = skateSegment(xBarray(1), yBarray(1), tharray(1) + thetaB, 0.25);

trajGData  = plot(xGarray(1), yGarray(1), 'b-'); hold on;
bodyData   = plot(bx, by, 'k-', 'LineWidth', 1.5);
skateAData = plot(ax, ay, 'r-', 'LineWidth', 4);
skateBData = plot(cx, cy, 'g-', 'LineWidth', 4);
GData      = plot(xGarray(1), yGarray(1), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');
legendText = {'G Trajectory', 'Body', 'Skate A', 'Skate B', 'G'};
if ~parallelSkates
    % skate normal lines, which meet at C
    nAData = plot([xAarray(1) rC(1)], [yAarray(1) rC(2)], 'r:');
    nBData = plot([xBarray(1) rC(1)], [yBarray(1) rC(2)], 'g:');
    plot(rC(1), rC(2), 'kx', 'MarkerSize', 12, 'LineWidth', 2);
    legendText = [legendText, {'n_A line', 'n_B line', 'C'}];
end

legend(legendText);
xlabel('x (m)');
ylabel('y (m)');
grid on;
axis equal;
axis(lim);

tic;
t = 0;
while t <= tf
    tnow_idx = find(tarray <= t, 1, "last");
    if ~isempty(tnow_idx)
        [bx, by] = bodyOutline(xGarray(tnow_idx), yGarray(tnow_idx), tharray(tnow_idx), p.a, p.b);
        [ax, ay] = skateSegment(xAarray(tnow_idx), yAarray(tnow_idx), tharray(tnow_idx) + thetaA, 0.25);
        [cx, cy] = skateSegment(xBarray(tnow_idx), yBarray(tnow_idx), tharray(tnow_idx) + thetaB, 0.25);
        trajGData.XData = xGarray(1:tnow_idx);
        trajGData.YData = yGarray(1:tnow_idx);
        bodyData.XData = bx;
        bodyData.YData = by;
        skateAData.XData = ax;
        skateAData.YData = ay;
        skateBData.XData = cx;
        skateBData.YData = cy;
        GData.XData = xGarray(tnow_idx);
        GData.YData = yGarray(tnow_idx);
        if ~parallelSkates
            nAData.XData = [xAarray(tnow_idx) rC(1)];
            nAData.YData = [yAarray(tnow_idx) rC(2)];
            nBData.XData = [xBarray(tnow_idx) rC(1)];
            nBData.YData = [yBarray(tnow_idx) rC(2)];
        end
        title("t = " + num2str(tarray(tnow_idx), '%.2f') + " s");
    end

    drawnow limitrate;
    t = toc * speedupFactor;
end


function [x, y] = bodyOutline(xG, yG, th, a, b)
    % ellipse with semi-axes a (body x) and b (body y), centred at G
    s = linspace(0, 2*pi, 100);
    x = xG + a * cos(s) * cos(th) - b * sin(s) * sin(th);
    y = yG + a * cos(s) * sin(th) + b * sin(s) * cos(th);
end

function [x, y] = skateSegment(xS, yS, ang, len)
    % short segment through S along the skate direction
    x = xS + [-1 1] * len/2 * cos(ang);
    y = yS + [-1 1] * len/2 * sin(ang);
end
