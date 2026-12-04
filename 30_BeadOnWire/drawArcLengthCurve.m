clear; close all; clc;

%%% Curve y = c s^2, s = arc length from origin
%%% dx/ds = sqrt(1 - (dy/ds)^2), dy/ds = 2cs, integrated with ode45

c = 0.5;
sMax = 1/(2*c);                         % |dy/ds| = |2cs| <= 1

% State z = [x; y], independent variable is s
curveODE = @(s, z) [sqrt(max(0, 1 - 4*c^2*s^2)); 2*c*s];

small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);

sarray = linspace(0, sMax, 500);
[~, zPos] = ode45(curveODE,  sarray, [0; 0], odeOptions);   % s >= 0
[~, zNeg] = ode45(curveODE, -sarray, [0; 0], odeOptions);   % s <= 0

xcurve = [flipud(zNeg(2:end, 1)); zPos(:, 1)];
ycurve = [flipud(zNeg(2:end, 2)); zPos(:, 2)];

% Closed form check: cycloid x = a(th + sin th), y = a(1 - cos th), a = 1/(8c)
a = 1/(8*c);
th = linspace(-pi, pi, 500);
xcyc = a*(th + sin(th));
ycyc = a*(1 - cos(th));

% error vs closed form at the same s: sin(th/2) = 2cs
thS = 2*asin(2*c*[-flipud(sarray(2:end)'); sarray']);
fprintf('max |x_ode - x_cyc| = %.2e\n', max(abs(xcurve - a*(thS + sin(thS)))));

figure('Name', 'Curve');
plot(xcurve, ycurve, 'k-', 'LineWidth', 2); hold on;
plot(xcyc, ycyc, 'r--', 'LineWidth', 1);
plot(0, 0, 'k.', 'MarkerSize', 20);
legend('y = c s^2 (ODE)', 'Cycloid, a = 1/(8c)', 's = 0');
xlabel('x (m)');
ylabel('y (m)');
title("y = c s^2,  c = " + num2str(c));
grid on;
axis equal;

exportgraphics(findobj('Name', 'Curve'), fullfile('imgs', 'arcLengthCurve.png'), 'Resolution', 200);
