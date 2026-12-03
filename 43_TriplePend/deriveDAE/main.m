clear; close all; clc;

%%% Triple pendulum with rods with mass: DAE vs AMB (Newton-Euler, ../deriveNE)
%%% Run deriveDAE.m first if triplePendDAEAb.m is missing.

addpath(fullfile('..', 'deriveNE'));   % for triplePendNErhs / triplePendNEAb

saveFigs = false;               % true -> write PNGs to ../imgs
imgDir = fullfile('..', 'imgs');

% System Params (uniform rods: d = l/2, I_G = m l^2 / 12)
p.m1 = 1;  p.m2 = 1;  p.m3 = 1;
p.l1 = 1;  p.l2 = 1;  p.l3 = 1;
p.d1 = p.l1 / 2;  p.d2 = p.l2 / 2;  p.d3 = p.l3 / 2;
p.I1 = p.m1 * p.l1^2 / 12;
p.I2 = p.m2 * p.l2^2 / 12;
p.I3 = p.m3 * p.l3^2 / 12;
p.g = 1;

m1 = p.m1; m2 = p.m2; m3 = p.m3;
l1 = p.l1; l2 = p.l2; l3 = p.l3;
d1 = p.d1; d2 = p.d2; d3 = p.d3;
I1 = p.I1; I2 = p.I2; I3 = p.I3; g = p.g;

% ICs (absolute angles measured from -j): all rods horizontal, at rest
theta1 = pi/2;
theta2 = pi/2;
theta3 = pi/2;
theta1dot = 0;
theta2dot = 0;
theta3dot = 0;

er = @(th) [sin(th); -cos(th)];
et = @(th) [cos(th);  sin(th)];   % d(er)/dth

% consistent ICs: CoM positions/velocities computed from the angles
rG10 = d1 * er(theta1);
vG10 = d1 * theta1dot * et(theta1);
rE0  = l1 * er(theta1);
vE0  = l1 * theta1dot * et(theta1);
rG20 = rE0 + d2 * er(theta2);
vG20 = vE0 + d2 * theta2dot * et(theta2);
rW0  = rE0 + l2 * er(theta2);
vW0  = vE0 + l2 * theta2dot * et(theta2);
rG30 = rW0 + d3 * er(theta3);
vG30 = vW0 + d3 * theta3dot * et(theta3);

z0DAE = [rG10; theta1; rG20; theta2; rG30; theta3; ...
         vG10; theta1dot; vG20; theta2dot; vG30; theta3dot];
z0NE  = [theta1; theta2; theta3; theta1dot; theta2dot; theta3dot];

% Time Params
t0 = 0;
tf = 20;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 1;

% Solve ODEs
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
solDAE = ode45(@(t, z) triplePendDAErhs(t, z, p), tspan, z0DAE, odeOptions);
solNE  = ode45(@(t, z) triplePendNErhs(t, z, p),  tspan, z0NE,  odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zDAE = deval(solDAE, tarray);
zNE  = deval(solNE,  tarray);

xG1 = zDAE(1, :);  yG1 = zDAE(2, :);  th1 = zDAE(3, :);
xG2 = zDAE(4, :);  yG2 = zDAE(5, :);  th2 = zDAE(6, :);
xG3 = zDAE(7, :);  yG3 = zDAE(8, :);  th3 = zDAE(9, :);
vxG1 = zDAE(10,:); vyG1 = zDAE(11,:); th1d = zDAE(12,:);
vxG2 = zDAE(13,:); vyG2 = zDAE(14,:); th2d = zDAE(15,:);
vxG3 = zDAE(16,:); vyG3 = zDAE(17,:); th3d = zDAE(18,:);

% Points from the DAE solution (each pin from the rod before it)
xEarray = xG1 + (l1 - d1) * sin(th1);
yEarray = yG1 - (l1 - d1) * cos(th1);
xWarray = xG2 + (l2 - d2) * sin(th2);
yWarray = yG2 - (l2 - d2) * cos(th2);
xDarray = xG3 + (l3 - d3) * sin(th3);
yDarray = yG3 - (l3 - d3) * cos(th3);
origin = [0; 0];

% Same tip point from the NE solution
xDNE = l1 * sin(zNE(1, :)) + l2 * sin(zNE(2, :)) + l3 * sin(zNE(3, :));
yDNE = -l1 * cos(zNE(1, :)) - l2 * cos(zNE(2, :)) - l3 * cos(zNE(3, :));

% Constraint errors (pin gaps), position level
gapO = hypot(xG1 - d1 * sin(th1), yG1 + d1 * cos(th1));
gapE = hypot(xEarray - (xG2 - d2 * sin(th2)), yEarray - (yG2 + d2 * cos(th2)));
gapW = hypot(xWarray - (xG3 - d3 * sin(th3)), yWarray - (yG3 + d3 * cos(th3)));

% Energy from the DAE states (should be constant)
KE = 0.5 * (m1 * (vxG1.^2 + vyG1.^2) + m2 * (vxG2.^2 + vyG2.^2) + m3 * (vxG3.^2 + vyG3.^2)) ...
   + 0.5 * (I1 * th1d.^2 + I2 * th2d.^2 + I3 * th3d.^2);
PE = g * (m1 * yG1 + m2 * yG2 + m3 * yG3);
TE = KE + PE;

fprintf('max |th_DAE - th_NE| over t <= %g: %.2e\n', tf, ...
        max(max(abs([th1; th2; th3] - zNE(1:3, :)))));
fprintf('max pin gap: O %.2e, E %.2e, W %.2e\n', max(gapO), max(gapE), max(gapW));
fprintf('max energy drift: %.2e\n', max(abs(TE - TE(1))));

% Plot: trajectory of D, DAE vs NE
figure('Name', 'Trajectory', 'Position', [100 100 560 520])
plot(xDNE, yDNE, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(xDarray, yDarray, 'b-', 'LineWidth', 0.8);
plot(xDarray(1), yDarray(1), 'b.', 'MarkerSize', 20);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);
legend('D (AMB)', 'D (DAE)', 'D Start', 'O', 'Location', 'southoutside', 'Orientation', 'horizontal');
xlabel('x (m)');
ylabel('y (m)');
title(sprintf('Path of the tip D, t \\in [0, %g]', tf));
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2 + l3));
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_trajectory.png'), 'Resolution', 200); end

% Plot: DAE vs NE angle difference
figure('Name', 'DAE vs AMB', 'Position', [100 100 700 350])
semilogy(tarray, abs(th1 - zNE(1, :)) + eps, 'r-'); hold on;
semilogy(tarray, abs(th2 - zNE(2, :)) + eps, 'g-');
semilogy(tarray, abs(th3 - zNE(3, :)) + eps, 'b-');
legend('|\Delta\theta_1|', '|\Delta\theta_2|', '|\Delta\theta_3|', 'Location', 'southeast');
xlabel('t (s)');
ylabel('|\theta^{DAE} - \theta^{AMB}| (rad)');
title('DAE vs AMB');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_vsAMB.png'), 'Resolution', 200); end

% Plot: checks
figure('Name', 'Checks', 'Position', [100 100 700 500])
subplot(2, 1, 1)
semilogy(tarray, gapO + eps, 'k-'); hold on;
semilogy(tarray, gapE + eps, 'r-');
semilogy(tarray, gapW + eps, 'g-');
legend('pin O', 'pin E', 'pin W', 'Location', 'southeast');
ylabel('pin gap (m)');
title('Constraint drift');
grid on;
subplot(2, 1, 2)
plot(tarray, TE - TE(1), 'k-');
xlabel('t (s)');
ylabel('E(t) - E(0)');
title('Total energy drift');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_checks.png'), 'Resolution', 200); end

% Plot: strobe of the first 4 s
figure('Name', 'Strobe', 'Position', [100 100 560 520])
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20); hold on;
idx = find(tarray <= 4);
idx = idx(1:100:end);
cols = parula(numel(idx));
for k = 1:numel(idx)
    n = idx(k);
    plot([origin(1) xEarray(n) xWarray(n) xDarray(n)], ...
         [origin(2) yEarray(n) yWarray(n) yDarray(n)], ...
         '-', 'Color', cols(k, :), 'LineWidth', 1.5);
end
plot(xDarray(1:idx(end)), yDarray(1:idx(end)), 'k:');
colormap(parula); cb = colorbar; caxis([0 4]); cb.Label.String = 't (s)';
xlabel('x (m)');
ylabel('y (m)');
title('Configurations every 0.2 s (DAE)');
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2 + l3));
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_strobe.png'), 'Resolution', 200); end

% Animation
figure('Name', 'Animation');

trajDData = plot(xDarray(1), yDarray(1), 'b-'); hold on;
armLine = plot([origin(1) xEarray(1) xWarray(1) xDarray(1)], ...
               [origin(2) yEarray(1) yWarray(1) yDarray(1)], 'k-', 'LineWidth', 4);
comData = plot([xG1(1) xG2(1) xG3(1)], [yG1(1) yG2(1) yG3(1)], 'ro', ...
               'MarkerSize', 6, 'MarkerFaceColor', 'r');
jointData = plot([xEarray(1) xWarray(1)], [yEarray(1) yWarray(1)], 'k.', 'MarkerSize', 25);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);

legend('D Trajectory', 'Rods', 'G_1, G_2, G_3', 'E, W', 'O');
xlabel('x (m)');
ylabel('y (m)');
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2 + l3));

tic;
t = 0;
while t <= tf
    tnow_idx = find(tarray <= t, 1, "last");
    if ~isempty(tnow_idx)
        xEnow = xEarray(tnow_idx);  yEnow = yEarray(tnow_idx);
        xWnow = xWarray(tnow_idx);  yWnow = yWarray(tnow_idx);
        xDnow = xDarray(tnow_idx);  yDnow = yDarray(tnow_idx);
        trajDData.XData = xDarray(1:tnow_idx);
        trajDData.YData = yDarray(1:tnow_idx);
        armLine.XData = [origin(1) xEnow xWnow xDnow];
        armLine.YData = [origin(2) yEnow yWnow yDnow];
        comData.XData = [xG1(tnow_idx) xG2(tnow_idx) xG3(tnow_idx)];
        comData.YData = [yG1(tnow_idx) yG2(tnow_idx) yG3(tnow_idx)];
        jointData.XData = [xEnow xWnow];
        jointData.YData = [yEnow yWnow];
    end

    drawnow limitrate;
    t = toc * speedupFactor;
end
