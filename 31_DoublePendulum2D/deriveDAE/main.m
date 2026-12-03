clear; close all; clc;

%%% Double pendulum with rods with mass: DAE vs AMB (Newton-Euler)
%%% Run deriveDAE.m (and ../deriveNE/deriveNewtonEulerRodsWithMass.m) first if the Ab files are missing.

addpath(fullfile('..', 'deriveNE'));   % doublePendMassNErhs / doublePendMassNEAb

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

er = @(th) [sin(th); -cos(th)];
et = @(th) [cos(th);  sin(th)];   % d(er)/dth

rG10 = d1 * er(theta1);
vG10 = d1 * theta1dot * et(theta1);
rE0  = l1 * er(theta1);
vE0  = l1 * theta1dot * et(theta1);
rG20 = rE0 + d2 * er(theta2);
vG20 = vE0 + d2 * theta2dot * et(theta2);

% consistent ICs: CoM positions/velocities computed from the angles
z0DAE = [rG10; theta1; rG20; theta2; vG10; theta1dot; vG20; theta2dot];
z0NE  = [theta1; theta2; theta1dot; theta2dot];

% Time Params
t0 = 0;
tf = 30;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 1;

% Solve ODEs
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
solDAE = ode45(@(t, z) doublePendDAErhs(t, z, p),   tspan, z0DAE, odeOptions);
solNE  = ode45(@(t, z) doublePendMassNErhs(t, z, p), tspan, z0NE,  odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zDAE = deval(solDAE, tarray);
zNE  = deval(solNE,  tarray);

xG1 = zDAE(1, :);  yG1 = zDAE(2, :);  th1 = zDAE(3, :);
xG2 = zDAE(4, :);  yG2 = zDAE(5, :);  th2 = zDAE(6, :);
vxG1 = zDAE(7, :); vyG1 = zDAE(8, :); th1d = zDAE(9, :);
vxG2 = zDAE(10,:); vyG2 = zDAE(11,:); th2d = zDAE(12,:);

% Points from the DAE solution (E and P from the rods they belong to)
xEarray = xG1 + (l1 - d1) * sin(th1);
yEarray = yG1 - (l1 - d1) * cos(th1);
xParray = xG2 + (l2 - d2) * sin(th2);
yParray = yG2 - (l2 - d2) * cos(th2);
origin = [0; 0];

% Same points from the NE solution
xPNE = l1 * sin(zNE(1, :)) + l2 * sin(zNE(2, :));
yPNE = -l1 * cos(zNE(1, :)) - l2 * cos(zNE(2, :));

% Constraint errors (pin gaps), position level
gapO = hypot(xG1 - d1 * sin(th1), yG1 + d1 * cos(th1));
gapE = hypot(xEarray - (xG2 - d2 * sin(th2)), yEarray - (yG2 + d2 * cos(th2)));

% Energy from the DAE states (should be constant)
KE = 0.5 * (m1 * (vxG1.^2 + vyG1.^2) + m2 * (vxG2.^2 + vyG2.^2)) ...
   + 0.5 * (I1 * th1d.^2 + I2 * th2d.^2);
PE = g * (m1 * yG1 + m2 * yG2);
TE = KE + PE;

fprintf('max |th_DAE - th_NE| over t <= %g: %.2e\n', tf, ...
        max(max(abs([th1; th2] - zNE(1:2, :)))));
fprintf('max pin gap: O %.2e, E %.2e\n', max(gapO), max(gapE));
fprintf('max energy drift: %.2e\n', max(abs(TE - TE(1))));

% Plot: trajectory of P, DAE vs NE
figure('Name', 'Trajectory', 'Position', [100 100 560 520])
plot(xPNE, yPNE, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(xParray, yParray, 'b-', 'LineWidth', 0.8);
plot(xParray(1), yParray(1), 'b.', 'MarkerSize', 20);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);
legend('P (AMB)', 'P (DAE)', 'P Start', 'O', 'Location', 'southoutside', 'Orientation', 'horizontal');
xlabel('x (m)');
ylabel('y (m)');
title('Path of the forearm end P, t \in [0, 30]');
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2));
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'massDAE_trajectory.png'), 'Resolution', 200); end

% Plot: DAE vs NE angle difference
figure('Name', 'DAE vs AMB', 'Position', [100 100 700 350])
semilogy(tarray, abs(th1 - zNE(1, :)) + eps, 'r-'); hold on;
semilogy(tarray, abs(th2 - zNE(2, :)) + eps, 'b-');
legend('|\theta_1^{DAE} - \theta_1^{AMB}|', '|\theta_2^{DAE} - \theta_2^{AMB}|', 'Location', 'southeast');
xlabel('t (s)');
ylabel('difference (rad)');
title('DAE vs AMB');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'massDAE_vsAMB.png'), 'Resolution', 200); end

% Plot: checks
figure('Name', 'Checks', 'Position', [100 100 700 500])
subplot(2, 1, 1)
semilogy(tarray, gapO + eps, 'k-'); hold on;
semilogy(tarray, gapE + eps, 'r-');
legend('pin O', 'pin E', 'Location', 'southeast');
ylabel('pin gap (m)');
title('Constraint drift');
grid on;
subplot(2, 1, 2)
plot(tarray, TE - TE(1), 'k-');
xlabel('t (s)');
ylabel('E(t) - E(0)');
title('Total energy drift');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'massDAE_checks.png'), 'Resolution', 200); end

% Plot: strobe of the first 4 s
figure('Name', 'Strobe', 'Position', [100 100 560 520])
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20); hold on;
idx = find(tarray <= 4);
idx = idx(1:100:end);
cols = parula(numel(idx));
for k = 1:numel(idx)
    n = idx(k);
    plot([origin(1) xEarray(n) xParray(n)], [origin(2) yEarray(n) yParray(n)], ...
         '-', 'Color', cols(k, :), 'LineWidth', 1.5);
end
plot(xParray(1:idx(end)), yParray(1:idx(end)), 'k:');
colormap(parula); cb = colorbar; caxis([0 4]); cb.Label.String = 't (s)';
xlabel('x (m)');
ylabel('y (m)');
title('Configurations every 0.3 s (DAE)');
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2));
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'massDAE_strobe.png'), 'Resolution', 200); end

% Animation
figure('Name', 'Animation');

trajPData = plot(xParray(1), yParray(1), 'b-'); hold on;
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
