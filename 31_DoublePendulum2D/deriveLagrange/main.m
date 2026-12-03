clear; close all; clc;

%%% Double pendulum with rods with mass: Lagrange vs AMB (../deriveNE) and DAE (../deriveDAE)
%%% Run deriveLagrange.m first if doublePendLagrangeMb.m is missing.

addpath(fullfile('..', 'deriveNE'));    % doublePendMassNErhs / doublePendMassNEAb
addpath(fullfile('..', 'deriveDAE'));   % doublePendDAErhs / doublePendDAEAb

saveFigs = false;               % true -> write PNGs to ../imgs
imgDir = fullfile('..', 'imgs');

% System Params (uniform rods: d = l/2, I_G = m l^2 / 12)
p.m1 = 1;  p.m2 = 1;
p.l1 = 1;  p.l2 = 1;
p.d1 = p.l1 / 2;  p.d2 = p.l2 / 2;
p.I1 = p.m1 * p.l1^2 / 12;
p.I2 = p.m2 * p.l2^2 / 12;
p.g = 1;

m1 = p.m1; m2 = p.m2; l1 = p.l1; l2 = p.l2;
d1 = p.d1; d2 = p.d2; I1 = p.I1; I2 = p.I2; g = p.g;

% ICs: upper arm horizontal to the right, forearm vertical up, at rest
% (absolute angles measured from -j)
theta1 = pi/2;
theta2 = pi;
theta1dot = 0;
theta2dot = 0;

z0 = [theta1; theta2; theta1dot; theta2dot];

% consistent ICs for the DAE: CoM positions/velocities from the angles
er = @(th) [sin(th); -cos(th)];
et = @(th) [cos(th);  sin(th)];   % d(er)/dth
rG10 = d1 * er(theta1);
vG10 = d1 * theta1dot * et(theta1);
rE0  = l1 * er(theta1);
vE0  = l1 * theta1dot * et(theta1);
rG20 = rE0 + d2 * er(theta2);
vG20 = vE0 + d2 * theta2dot * et(theta2);
z0DAE = [rG10; theta1; rG20; theta2; vG10; theta1dot; vG20; theta2dot];

% Time Params
t0 = 0;
tf = 30;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 1;

% Solve ODEs
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
solL   = ode45(@(t, z) doublePendLagrangerhs(t, z, p), tspan, z0,    odeOptions);
solNE  = ode45(@(t, z) doublePendMassNErhs(t, z, p),   tspan, z0,    odeOptions);
solDAE = ode45(@(t, z) doublePendDAErhs(t, z, p),      tspan, z0DAE, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zL   = deval(solL,   tarray);
zNE  = deval(solNE,  tarray);
zDAE = deval(solDAE, tarray);

th1 = zL(1, :);  th2 = zL(2, :);
th1d = zL(3, :); th2d = zL(4, :);

% Points
xEarray = l1 * sin(th1);
yEarray = -l1 * cos(th1);
xParray = xEarray + l2 * sin(th2);
yParray = yEarray - l2 * cos(th2);
xG1 = d1 * sin(th1);       yG1 = -d1 * cos(th1);
xG2 = xEarray + d2 * sin(th2);  yG2 = yEarray - d2 * cos(th2);
origin = [0; 0];

xPNE = l1 * sin(zNE(1, :)) + l2 * sin(zNE(2, :));
yPNE = -l1 * cos(zNE(1, :)) - l2 * cos(zNE(2, :));

% Energy: T = 1/2 thd' M thd (M from Lagrange), V = sum m g yG
TE = zeros(size(tarray));
for n = 1:numel(tarray)
    [M, ~] = doublePendLagrangeMb(th1(n), th2(n), th1d(n), th2d(n), m1, m2, l1, l2, d1, d2, I1, I2, g);
    thd = [th1d(n); th2d(n)];
    TE(n) = 0.5 * thd' * M * thd + g * (m1 * yG1(n) + m2 * yG2(n));
end

dNE  = max(abs([th1; th2] - zNE(1:2, :)), [], 1);
dDAE = max(abs([th1; th2] - zDAE([3 6], :)), [], 1);

fprintf('max |th_L - th_NE|  over t <= %g: %.2e\n', tf, max(dNE));
fprintf('max |th_L - th_DAE| over t <= %g: %.2e\n', tf, max(dDAE));
fprintf('max energy drift: %.2e\n', max(abs(TE - TE(1))));

% Plot: trajectory of P, Lagrange vs NE
figure('Name', 'Trajectory', 'Position', [100 100 560 520])
plot(xPNE, yPNE, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(xParray, yParray, 'm-', 'LineWidth', 0.8);
plot(xParray(1), yParray(1), 'm.', 'MarkerSize', 20);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);
legend('P (AMB)', 'P (Lagrange)', 'P Start', 'O', 'Location', 'southoutside', 'Orientation', 'horizontal');
xlabel('x (m)');
ylabel('y (m)');
title(sprintf('Path of the forearm end P, t \\in [0, %g]', tf));
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2));
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'lagrange_trajectory.png'), 'Resolution', 200); end

% Plot: comparisons and energy
figure('Name', 'Checks', 'Position', [100 100 700 500])
subplot(2, 1, 1)
semilogy(tarray, dNE + eps, 'r-'); hold on;
semilogy(tarray, dDAE + eps, 'b-');
legend('vs AMB', 'vs DAE', 'Location', 'southeast');
ylabel('max_i |\Delta\theta_i| (rad)');
title('Lagrange vs AMB and DAE');
grid on;
subplot(2, 1, 2)
plot(tarray, TE - TE(1), 'k-');
xlabel('t (s)');
ylabel('E(t) - E(0)');
title('Total energy drift (Lagrange)');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'lagrange_checks.png'), 'Resolution', 200); end

% Animation
figure('Name', 'Animation');

trajPData = plot(xParray(1), yParray(1), 'm-'); hold on;
armLine = plot([origin(1) xEarray(1) xParray(1)], [origin(2) yEarray(1) yParray(1)], 'k-', 'LineWidth', 4);
comData = plot([xG1(1) xG2(1)], [yG1(1) yG2(1)], 'ro', 'MarkerSize', 6, 'MarkerFaceColor', 'r');
jointEData = plot(xEarray(1), yEarray(1), 'k.', 'MarkerSize', 25);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);

legend('P Trajectory', 'Rods', 'G_1, G_2', 'E', 'O');
xlabel('x (m)');
ylabel('y (m)');
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2));

tic;
t = 0;
while t <= tf
    tnow_idx = find(tarray <= t, 1, "last");
    if ~isempty(tnow_idx)
        xEnow = xEarray(tnow_idx);  yEnow = yEarray(tnow_idx);
        xPnow = xParray(tnow_idx);  yPnow = yParray(tnow_idx);
        trajPData.XData = xParray(1:tnow_idx);
        trajPData.YData = yParray(1:tnow_idx);
        armLine.XData = [origin(1) xEnow xPnow];
        armLine.YData = [origin(2) yEnow yPnow];
        comData.XData = [xG1(tnow_idx) xG2(tnow_idx)];
        comData.YData = [yG1(tnow_idx) yG2(tnow_idx)];
        jointEData.XData = xEnow;  jointEData.YData = yEnow;
    end

    drawnow limitrate;
    t = toc * speedupFactor;
end
