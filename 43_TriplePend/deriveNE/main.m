clear; close all; clc;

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

% ICs (absolute angles measured from -j)
theta1 = pi/2;
theta2 = pi/2;
theta3 = pi/2;
theta1dot = 0;
theta2dot = 0;
theta3dot = 0;

z0 = [theta1; theta2; theta3; theta1dot; theta2dot; theta3dot];

% Time Params
t0 = 0;
tf = 20;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 1;

% Solve ODE
odefunc = @(t, z) triplePendNErhs(t, z, p);
small = 1e-8;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
sol = ode45(odefunc, tspan, z0, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zarray = deval(sol, tarray);

th1 = zarray(1, :);  th2 = zarray(2, :);  th3 = zarray(3, :);
th1d = zarray(4, :); th2d = zarray(5, :); th3d = zarray(6, :);

% Points: E (elbow), W (wrist), D (tip)
xEarray = l1 * sin(th1);
yEarray = -l1 * cos(th1);
xWarray = xEarray + l2 * sin(th2);
yWarray = yEarray - l2 * cos(th2);
xDarray = xWarray + l3 * sin(th3);
yDarray = yWarray - l3 * cos(th3);
origin = [0; 0];

% Energy check (should be constant -- no dissipation)
yG1 = -d1 * cos(th1);
yG2 = -l1 * cos(th1) - d2 * cos(th2);
yG3 = -l1 * cos(th1) - l2 * cos(th2) - d3 * cos(th3);
vG1sq = (d1 * th1d).^2;
vG2sq = (l1 * th1d .* cos(th1) + d2 * th2d .* cos(th2)).^2 ...
      + (l1 * th1d .* sin(th1) + d2 * th2d .* sin(th2)).^2;
vG3sq = (l1 * th1d .* cos(th1) + l2 * th2d .* cos(th2) + d3 * th3d .* cos(th3)).^2 ...
      + (l1 * th1d .* sin(th1) + l2 * th2d .* sin(th2) + d3 * th3d .* sin(th3)).^2;
KE = 0.5 * (m1 * vG1sq + m2 * vG2sq + m3 * vG3sq) ...
   + 0.5 * (I1 * th1d.^2 + I2 * th2d.^2 + I3 * th3d.^2);
PE = g * (m1 * yG1 + m2 * yG2 + m3 * yG3);
TE = KE + PE;

figure('Name', 'Energy')
plot(tarray, TE - TE(1), 'k-');
xlabel('t (s)');
ylabel('E(t) - E(0)');
title('Total energy drift');
grid on;

% Plot
figure('Name', 'Trajectory')
plot(xDarray, yDarray, 'b-'); hold on;
plot(xWarray, yWarray, 'g-');
plot(xEarray, yEarray, 'r-');
plot(xDarray(1), yDarray(1), 'b.', 'MarkerSize', 20);
plot(xWarray(1), yWarray(1), 'g.', 'MarkerSize', 20);
plot(xEarray(1), yEarray(1), 'r.', 'MarkerSize', 20);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);

legend('D (tip)', 'W (wrist)', 'E (elbow)', 'D Start', 'W Start', 'E Start', 'O');
xlabel('x (m)');
ylabel('y (m)');
grid on;
axis equal;

% Animation
figure('Name', 'Animation');

trajDData = plot(xDarray(1), yDarray(1), 'b-'); hold on;
armLine = plot([origin(1) xEarray(1) xWarray(1) xDarray(1)], ...
               [origin(2) yEarray(1) yWarray(1) yDarray(1)], 'k-', 'LineWidth', 4);
jointEData = plot(xEarray(1), yEarray(1), 'r.', 'MarkerSize', 25);
jointWData = plot(xWarray(1), yWarray(1), 'g.', 'MarkerSize', 25);
tipDData = plot(xDarray(1), yDarray(1), 'b.', 'MarkerSize', 25);
plot(origin(1), origin(2), 'k.', 'MarkerSize', 20);

legend('D Trajectory', 'Rods', 'E', 'W', 'D', 'O');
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
        jointEData.XData = xEnow;  jointEData.YData = yEnow;
        jointWData.XData = xWnow;  jointWData.YData = yWnow;
        tipDData.XData = xDnow;    tipDData.YData = yDnow;
    end

    drawnow limitrate;
    t = toc * speedupFactor;
end
