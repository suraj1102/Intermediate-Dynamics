clear; close all; clc;

%%% Triple pendulum with rods with mass: Lagrange vs AMB (../deriveNE) and DAE (../deriveDAE)
%%% Run deriveLagrange.m first if triplePendLagrangeMb.m is missing.

addpath(fullfile('..', 'deriveNE'));    % triplePendNErhs / triplePendNEAb
addpath(fullfile('..', 'deriveDAE'));   % triplePendDAErhs / triplePendDAEAb

saveFigs = false;               % true -> write PNGs to ../imgs
imgDir = fullfile('..', 'imgs');

% System Params (uniform rods: d = l/2, I_G = m l^2 / 12)
p.m1 = 1;  p.m2 = 1;  p.m3 = 1;
p.l1 = 1;  p.l2 = 1;  p.l3 = 1;
p.d1 = p.l1 / 2;  p.d2 = p.l2 / 2;  p.d3 = p.l3 / 2;
p.I1 = p.m1 * p.l1^2 / 12;
p.I2 = p.m2 * p.l2^2 / 12;
p.I3 = p.m3 * p.l3^2 / 12;
p.g = 0;

m1 = p.m1; m2 = p.m2; m3 = p.m3;
l1 = p.l1; l2 = p.l2; l3 = p.l3;
d1 = p.d1; d2 = p.d2; d3 = p.d3;
I1 = p.I1; I2 = p.I2; I3 = p.I3; g = p.g;

% ICs (absolute angles measured from -j): all rods horizontal, at rest
theta1 = pi/2;
theta2 = pi/2;
theta3 = pi;
theta1dot = 1;
theta2dot = 1;
theta3dot = 1;

z0 = [theta1; theta2; theta3; theta1dot; theta2dot; theta3dot];

% consistent ICs for the DAE: CoM positions/velocities from the angles
er = @(th) [sin(th); -cos(th)];
et = @(th) [cos(th);  sin(th)];   % d(er)/dth
rG10 = d1 * er(theta1);           vG10 = d1 * theta1dot * et(theta1);
rE0  = l1 * er(theta1);           vE0  = l1 * theta1dot * et(theta1);
rG20 = rE0 + d2 * er(theta2);     vG20 = vE0 + d2 * theta2dot * et(theta2);
rW0  = rE0 + l2 * er(theta2);     vW0  = vE0 + l2 * theta2dot * et(theta2);
rG30 = rW0 + d3 * er(theta3);     vG30 = vW0 + d3 * theta3dot * et(theta3);
z0DAE = [rG10; theta1; rG20; theta2; rG30; theta3; ...
         vG10; theta1dot; vG20; theta2dot; vG30; theta3dot];

% Time Params
t0 = 0;
tf = 10;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 0.5;

% Solve ODEs
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
solL   = ode45(@(t, z) triplePendLagrangerhs(t, z, p), tspan, z0,    odeOptions);
solNE  = ode45(@(t, z) triplePendNErhs(t, z, p),       tspan, z0,    odeOptions);
solDAE = ode45(@(t, z) triplePendDAErhs(t, z, p),      tspan, z0DAE, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zL   = deval(solL,   tarray);
zNE  = deval(solNE,  tarray);
zDAE = deval(solDAE, tarray);

th1 = zL(1, :);  th2 = zL(2, :);  th3 = zL(3, :);
th1d = zL(4, :); th2d = zL(5, :); th3d = zL(6, :);

% Points
xEarray = l1 * sin(th1);             yEarray = -l1 * cos(th1);
xWarray = xEarray + l2 * sin(th2);   yWarray = yEarray - l2 * cos(th2);
xDarray = xWarray + l3 * sin(th3);   yDarray = yWarray - l3 * cos(th3);
xG1 = d1 * sin(th1);                 yG1 = -d1 * cos(th1);
xG2 = xEarray + d2 * sin(th2);       yG2 = yEarray - d2 * cos(th2);
xG3 = xWarray + d3 * sin(th3);       yG3 = yWarray - d3 * cos(th3);
origin = [0; 0];

xDNE = l1 * sin(zNE(1, :)) + l2 * sin(zNE(2, :)) + l3 * sin(zNE(3, :));
yDNE = -l1 * cos(zNE(1, :)) - l2 * cos(zNE(2, :)) - l3 * cos(zNE(3, :));

% Energy: T = 1/2 thd' M thd (M from Lagrange), V = sum m g yG
TE = zeros(size(tarray));
for n = 1:numel(tarray)
    [M, ~] = triplePendLagrangeMb(th1(n), th2(n), th3(n), th1d(n), th2d(n), th3d(n), ...
                                  m1, m2, m3, l1, l2, l3, d1, d2, d3, I1, I2, I3, g);
    thd = [th1d(n); th2d(n); th3d(n)];
    TE(n) = 0.5 * thd' * M * thd + g * (m1 * yG1(n) + m2 * yG2(n) + m3 * yG3(n));
end

dNE  = max(abs([th1; th2; th3] - zNE(1:3, :)), [], 1);
dDAE = max(abs([th1; th2; th3] - zDAE([3 6 9], :)), [], 1);

fprintf('max |th_L - th_NE|  over t <= %g: %.2e\n', tf, max(dNE));
fprintf('max |th_L - th_DAE| over t <= %g: %.2e\n', tf, max(dDAE));
fprintf('max energy drift: %.2e\n', max(abs(TE - TE(1))));

% Equation check with unequal parameters (equal ones can hide mass/length mix-ups):
% thdd from Lagrange vs AMB at random states
rng(1);
P = num2cell([0.7 1.3 2.1, 1.1 0.9 0.8, 0.45 0.6 0.3, 0.09 0.2 0.05, 1]);
errEq = 0;
for n = 1:20
    x = num2cell(4 * (rand(1, 6) - 0.5));
    [Mr, br] = triplePendLagrangeMb(x{:}, P{:});
    [Ar, cr] = triplePendNEAb(x{:}, P{:});
    errEq = max(errEq, norm(Mr \ br - Ar \ cr));
end
fprintf('max |thdd_L - thdd_NE| at 20 random states, unequal params: %.2e\n', errEq);

% Plot: trajectory of D, Lagrange vs NE
figure('Name', 'Trajectory', 'Position', [100 100 560 520])
plot(xDNE, yDNE, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 2.5); hold on;
plot(xDarray, yDarray, 'm-', 'LineWidth', 0.8);
plot(xDarray(1), yDarray(1), 'm.', 'MarkerSize', 20);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);
legend('D (AMB)', 'D (Lagrange)', 'D Start', 'O', 'Location', 'southoutside', 'Orientation', 'horizontal');
xlabel('x (m)');
ylabel('y (m)');
title(sprintf('Path of the tip D, t \\in [0, %g]', tf));
grid on;
axis equal;
axis([-1.1, 1.1, -1.1, 1.1] * (l1 + l2 + l3));
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'lagrange_trajectory.png'), 'Resolution', 200); end

% Plot: angles vs time
figure('Name', 'Angles', 'Position', [100 100 700 350])
plot(tarray, th1, 'r-'); hold on;
plot(tarray, th2, 'g-');
plot(tarray, th3, 'b-');
legend('\theta_1', '\theta_2', '\theta_3', 'Location', 'northwest');
xlabel('t (s)');
ylabel('\theta (rad)');
title('Absolute angles (Lagrange)');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'lagrange_angles.png'), 'Resolution', 200); end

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

trajDData = plot(xDarray(1), yDarray(1), 'm-'); hold on;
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
