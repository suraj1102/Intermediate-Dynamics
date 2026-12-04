clear; close all; clc;

% Curve
syms c real
curve = @(x) c*x^2;

% System Params
p.g = 9.81;
p.m = 1;
p.c = 0.1;

% ICs
x0 = 1;
xdot0 = 1;
z0 = [x0; xdot0];

% Time Params
t0 = 0;
tf = 10;
tspan = [t0 tf]; p.tspan = tspan;
speedupFactor = 1;

% Derive EoM + generate beadRHS.m
[odefunc, yfun, xdd] = deriveBead(curve, rmfield(p, 'tspan'));
disp(xdd);

% Solve ODE
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
sol = ode45(odefunc, tspan, z0, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
zarray = deval(sol, tarray);

xarray = zarray(1, :);
xdotarray = zarray(2, :);
yarray = yfun(xarray);

% Curve for plotting
pad = 0.2 * max(1e-3, max(xarray) - min(xarray));
xcurve = linspace(min(xarray) - pad, max(xarray) + pad, 400);
ycurve = yfun(xcurve);

% Animation
figure('Name', 'Animation');

plot(xcurve, ycurve, 'k--', 'LineWidth', 1.5); hold on;
trajData = plot(xarray(1), yarray(1), 'm-');
beadData = plot(xarray(1), yarray(1), 'b.', 'MarkerSize', 40);

legend('Wire', 'Bead Trajectory', 'Bead');
xlabel('x (m)');
ylabel('y (m)');
grid on;
axis equal;

tic;
t = 0;
while t <= tf
    tnow_idx = find(tarray <= t, 1, "last");
    if ~isempty(tnow_idx)
        trajData.XData = xarray(1:tnow_idx);
        trajData.YData = yarray(1:tnow_idx);
        beadData.XData = xarray(tnow_idx);
        beadData.YData = yarray(tnow_idx);
        title("t = " + num2str(tarray(tnow_idx), '%.2f') + " s");
    end

    drawnow limitrate;
    t = toc * speedupFactor;
end
