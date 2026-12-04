clear; close all; clc;

%%% One skate: rigid object (m, I_G) on a frictionless plane, no gravity.
%%% Skate S at body coords (dSx, dSy) from G, at angle thetaS to the body x-axis.
%%% Run deriveOneSkate.m first if oneSkateAb.m is missing.

saveFigs = false;               % true -> write PNGs to imgs
imgDir = 'imgs';

% System Params (uniform elliptical plate, semi-axes a, b)
p.a = 1.4;
p.b = 0.6;
p.m = 1;
p.I = p.m * (p.a^2 + p.b^2) / 4;
p.dSx = -0.8;                   % skate behind G (like a sled)
p.dSy = 0.2;
p.thetaS = 0;

m = p.m; I = p.I;
dSx = p.dSx; dSy = p.dSy; thetaS = p.thetaS;

% ICs: choose skate speed along the skate and spin, then back out vG
% so that vS . nS = 0 holds at t = 0 (DAE only enforces it at accel level)
xG0 = 0;
yG0 = 0;
theta0 = pi/3;
uS0 = -3;                        % speed of S along the skate
thetadot0 = 1.5;

rS_G0 = dSx * [cos(theta0); sin(theta0)] + dSy * [-sin(theta0); cos(theta0)];
lambdaS0 = [cos(theta0 + thetaS); sin(theta0 + thetaS)];
vS0 = uS0 * lambdaS0;
vG0 = vS0 - thetadot0 * [-rS_G0(2); rS_G0(1)];    % vG = vS - omega x rS/G

z0 = [xG0; yG0; theta0; vG0; thetadot0];

% Time Params
t0 = 0;
tf = 5;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 0.7;

% Solve ODE
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
sol = ode45(@(t, z) oneSkateRHS(t, z, p), tspan, z0, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zarray = deval(sol, tarray);

xGarray = zarray(1, :);
yGarray = zarray(2, :);
tharray = zarray(3, :);
vxGarray = zarray(4, :);
vyGarray = zarray(5, :);
thdarray = zarray(6, :);

% Skate point and its velocity
xSarray = xGarray + dSx * cos(tharray) - dSy * sin(tharray);
ySarray = yGarray + dSx * sin(tharray) + dSy * cos(tharray);
vxSarray = vxGarray - thdarray .* (ySarray - yGarray);
vySarray = vyGarray + thdarray .* (xSarray - xGarray);

% Constraint error: vS . nS (should stay 0)
nSx = -sin(tharray + thetaS);
nSy =  cos(tharray + thetaS);
Cerr = vxSarray .* nSx + vySarray .* nSy;

% Energy (no forces do work, should be constant)
TE = 0.5 * m * (vxGarray.^2 + vyGarray.^2) + 0.5 * I * thdarray.^2;

% Skate normal force
Narray = zeros(size(tarray));
for n = 1:numel(tarray)
    [A, b] = oneSkateAb(tharray(n), vxGarray(n), vyGarray(n), thdarray(n), m, I, dSx, dSy, thetaS);
    u = A \ b;
    Narray(n) = u(4);
end

fprintf('max |vS . nS|: %.2e\n', max(abs(Cerr)));
fprintf('max energy drift: %.2e\n', max(abs(TE - TE(1))));

% Axis limits for the plots / animation
lim = [min([xGarray xSarray]) max([xGarray xSarray]) min([yGarray ySarray]) max([yGarray ySarray])] ...
      + [-1 1 -1 1] * 1.2 * p.a;

% Plot: trajectories
figure('Name', 'Trajectory', 'Position', [100 100 560 520])
plot(xGarray, yGarray, 'b-', 'LineWidth', 1); hold on;
plot(xSarray, ySarray, 'r-', 'LineWidth', 1);
plot(xGarray(1), yGarray(1), 'b.', 'MarkerSize', 20);
plot(xSarray(1), ySarray(1), 'r.', 'MarkerSize', 20);
legend('G', 'S (skate)', 'G Start', 'S Start', 'Location', 'southoutside', 'Orientation', 'horizontal');
xlabel('x (m)');
ylabel('y (m)');
title(sprintf('Paths of G and S, t \\in [0, %g]', tf));
grid on;
axis equal;
axis(lim);
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'oneSkate_trajectory.png'), 'Resolution', 200); end

% Plot: checks + skate force
figure('Name', 'Checks', 'Position', [100 100 700 650])
subplot(3, 1, 1)
semilogy(tarray, abs(Cerr) + eps, 'k-');
ylabel('|v_S \cdot n_S| (m/s)');
title('Constraint drift');
grid on;
subplot(3, 1, 2)
plot(tarray, TE - TE(1), 'k-');
ylabel('E(t) - E(0)');
title('Total energy drift');
grid on;
subplot(3, 1, 3)
plot(tarray, Narray, 'b-');
xlabel('t (s)');
ylabel('N (N)');
title('Skate normal force');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'oneSkate_checks.png'), 'Resolution', 200); end

% Plot: strobe of the body every 0.25 s
figure('Name', 'Strobe', 'Position', [100 100 560 520])
plot(xGarray, yGarray, 'k:'); hold on;
idx = 1:round(0.25 / (tarray(2) - tarray(1))):numel(tarray);
cols = parula(numel(idx));
for k = 1:numel(idx)
    n = idx(k);
    [bx, by] = bodyOutline(xGarray(n), yGarray(n), tharray(n), p.a, p.b);
    [sx, sy] = skateSegment(xSarray(n), ySarray(n), tharray(n) + thetaS, 0.25);
    plot(bx, by, '-', 'Color', cols(k, :), 'LineWidth', 1);
    plot(sx, sy, '-', 'Color', cols(k, :), 'LineWidth', 4);
end
colormap(parula); cb = colorbar; caxis([0 tarray(idx(end))]); cb.Label.String = 't (s)';
xlabel('x (m)');
ylabel('y (m)');
title('Body and skate every 0.25 s');
grid on;
axis equal;
axis(lim);
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'oneSkate_strobe.png'), 'Resolution', 200); end

% Animation
figure('Name', 'Animation');

[bx, by] = bodyOutline(xGarray(1), yGarray(1), tharray(1), p.a, p.b);
[sx, sy] = skateSegment(xSarray(1), ySarray(1), tharray(1) + thetaS, 0.25);

trajGData = plot(xGarray(1), yGarray(1), 'b-'); hold on;
trajSData = plot(xSarray(1), ySarray(1), 'r-');
bodyData  = plot(bx, by, 'k-', 'LineWidth', 1.5);
skateData = plot(sx, sy, 'r-', 'LineWidth', 4);
GData     = plot(xGarray(1), yGarray(1), 'ko', 'MarkerSize', 8, 'MarkerFaceColor', 'k');

% legend('G Trajectory', 'S Trajectory', 'Body', 'Skate', 'G');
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
        [sx, sy] = skateSegment(xSarray(tnow_idx), ySarray(tnow_idx), tharray(tnow_idx) + thetaS, 0.25);
        trajGData.XData = xGarray(1:tnow_idx);
        trajGData.YData = yGarray(1:tnow_idx);
        trajSData.XData = xSarray(1:tnow_idx);
        trajSData.YData = ySarray(1:tnow_idx);
        bodyData.XData = bx;
        bodyData.YData = by;
        skateData.XData = sx;
        skateData.YData = sy;
        GData.XData = xGarray(tnow_idx);
        GData.YData = yGarray(tnow_idx);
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
