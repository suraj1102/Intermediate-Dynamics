clear; close all; clc;

%%% Four-bar linkage with rods that have mass, solved as a DAE (P43)
%%% Run derive4BarLinkage.m first if fourBarDAEAb.m is missing.

saveFigs = false;               % true -> write PNGs to ./imgs
imgDir = 'imgs';
if saveFigs && ~exist(imgDir, 'dir'), mkdir(imgDir); end

% System Params (uniform rods, density 1 kg/m: m = L, I_G = m L^2 / 12)
% Grashof crank-rocker: s + l = L1 + L2 <= L0 + L3, so link 1 can spin fully
p.L0 = 1;    p.L1 = 1;    p.L2 = 1;  p.L3 = 2;
p.m1 = p.L1; p.m2 = p.L2; p.m3 = p.L3;
p.I1 = p.m1 * p.L1^2 / 12;
p.I2 = p.m2 * p.L2^2 / 12;
p.I3 = p.m3 * p.L3^2 / 12;
p.g = 10;

L0 = p.L0; L1 = p.L1; L2 = p.L2; L3 = p.L3;
m1 = p.m1; m2 = p.m2; m3 = p.m3;
I1 = p.I1; I2 = p.I2; I3 = p.I3; g = p.g;

% ICs: choose link 1 (the 1 DOF); links 2, 3 follow from loop closure
theta1    = pi/2 - 0.05;     % absolute, CCW from +x
theta1dot = 0.2;        % rad/s, enough to carry the crank over the top

e  = @(th) [cos(th); sin(th)];
ep = @(th) [-sin(th); cos(th)];   % d(e)/dth

rO = [0; 0];
rC = [L0; -1];
rA = L1 * e(theta1);

% B = intersection of circle(A, L2) and circle(C, L3), upper branch
d  = norm(rC - rA);
a  = (L2^2 - L3^2 + d^2) / (2 * d);
h  = sqrt(L2^2 - a^2);
u  = (rC - rA) / d;
rB = rA + a * u + h * [-u(2); u(1)];
theta2 = atan2(rB(2) - rA(2), rB(1) - rA(1));
theta3 = atan2(rB(2) - rC(2), rB(1) - rC(1));

% velocity closure: L1 th1d ep1 + L2 th2d ep2 = L3 th3d ep3
w23 = [L2 * ep(theta2), -L3 * ep(theta3)] \ (-L1 * theta1dot * ep(theta1));
theta2dot = w23(1);
theta3dot = w23(2);

% consistent ICs: CoM positions/velocities from the angles
rG10 = rO + (L1/2) * e(theta1)
vG10 = (L1/2) * theta1dot * ep(theta1);
rG20 = rA + (L2/2) * e(theta2)
vG20 = L1 * theta1dot * ep(theta1) + (L2/2) * theta2dot * ep(theta2);
rG30 = rC + (L3/2) * e(theta3);
vG30 = (L3/2) * theta3dot * ep(theta3) + [0.0; -0.0];

% check my constraints
rO_G1 = -(L1/2) * e(theta1);       % pin O seen from G1
rA_G1 =  (L1/2) * e(theta1);       % pin A seen from G1
rA_G2 = -(L2/2) * e(theta2);       % pin A seen from G2
rB_G2 =  (L2/2) * e(theta2);       % pin B seen from G2
rC_G3 = -(L3/2) * e(theta3);       % pin C seen from G3
rB_G3 =  (L3/2) * e(theta3);       % pin B seen from G3

C_O = (rG10 + rO_G1) - rO                 % = 0, link 1 pinned to ground at O
C_A = (rG10 + rA_G1) - (rG20 + rA_G2)      % = 0, A shared by links 1, 2
C_B = (rG20 + rB_G2) - (rG30 + rB_G3)      % = 0, B shared by links 2, 3
C_C = (rG30 + rC_G3) - rC

z0 = [rG10; theta1; rG20; theta2; rG30; theta3; ...
      vG10; theta1dot; vG20; theta2dot; vG30; theta3dot];

% Time Params
t0 = 0;
tf = 10;
tspan = [t0 tf];
speedupFactor = 1;

% Solve ODEs
small = 1e-10;
odeOptions = odeset('RelTol', small, 'AbsTol', small);
sol = ode45(@(t, z) fourBarDAErhs(t, z, p), tspan, z0, odeOptions);

% Unpack ODE sol
tarray = linspace(t0, tf, 1e4+1);
z = deval(sol, tarray);

xG1 = z(1, :);  yG1 = z(2, :);  th1 = z(3, :);
xG2 = z(4, :);  yG2 = z(5, :);  th2 = z(6, :);
xG3 = z(7, :);  yG3 = z(8, :);  th3 = z(9, :);
vxG1 = z(10,:); vyG1 = z(11,:); th1d = z(12,:);
vxG2 = z(13,:); vyG2 = z(14,:); th2d = z(15,:);
vxG3 = z(16,:); vyG3 = z(17,:); th3d = z(18,:);

% Pins, each computed from both links that share it
xA1 = xG1 + (L1/2) * cos(th1);  yA1 = yG1 + (L1/2) * sin(th1);   % A from link 1
xA2 = xG2 - (L2/2) * cos(th2);  yA2 = yG2 - (L2/2) * sin(th2);   % A from link 2
xB2 = xG2 + (L2/2) * cos(th2);  yB2 = yG2 + (L2/2) * sin(th2);   % B from link 2
xB3 = xG3 + (L3/2) * cos(th3);  yB3 = yG3 + (L3/2) * sin(th3);   % B from link 3
xO1 = xG1 - (L1/2) * cos(th1);  yO1 = yG1 - (L1/2) * sin(th1);   % O from link 1
xC3 = xG3 - (L3/2) * cos(th3);  yC3 = yG3 - (L3/2) * sin(th3);   % C from link 3

% Constraint errors (pin gaps), position level
gapO = hypot(xO1 - rO(1), yO1 - rO(2));
gapA = hypot(xA1 - xA2, yA1 - yA2);
gapB = hypot(xB2 - xB3, yB2 - yB3);
gapC = hypot(xC3 - rC(1), yC3 - rC(2));

% Energy from the DAE states (should be constant)
KE = 0.5 * (m1 * (vxG1.^2 + vyG1.^2) + m2 * (vxG2.^2 + vyG2.^2) + m3 * (vxG3.^2 + vyG3.^2)) ...
   + 0.5 * (I1 * th1d.^2 + I2 * th2d.^2 + I3 * th3d.^2);
PE = g * (m1 * yG1 + m2 * yG2 + m3 * yG3);
TE = KE + PE;

% Pin forces (re-solve A u = b along the solution)
R = zeros(8, numel(tarray));    % [ROx ROy RAx RAy RBx RBy RCx RCy]
for n = 1:numel(tarray)
    [A, b] = fourBarDAEAb(th1(n), th2(n), th3(n), th1d(n), th2d(n), th3d(n), ...
                          m1, m2, m3, L1, L2, L3, I1, I2, I3, g);
    un = A \ b;
    R(:, n) = un(10:17);
end

fprintf('max pin gap: O %.2e, A %.2e, B %.2e, C %.2e\n', ...
        max(gapO), max(gapA), max(gapB), max(gapC));
fprintf('max energy drift: %.2e (E0 = %.4f)\n', max(abs(TE - TE(1))), TE(1));
fprintf('link 1 turned %.2f revolutions\n', (unwrap(th1(end)) - th1(1)) / (2*pi));

axisLims = [-L1 - 0.5, L0 + L3 + 0.5, -L1 - 0.5, L1 + L2 + 0.5];

% Plot: angles
figure('Name', 'Angles', 'Position', [100 100 700 350])
plot(tarray, unwrap(th1), 'r-', tarray, unwrap(th2), 'g-', tarray, unwrap(th3), 'b-');
legend('\theta_1', '\theta_2', '\theta_3', 'Location', 'northwest');
xlabel('t (s)');
ylabel('\theta (rad)');
title('Link angles (DAE)');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_angles.png'), 'Resolution', 200); end

% Plot: checks
figure('Name', 'Checks', 'Position', [100 100 700 500])
subplot(2, 1, 1)
semilogy(tarray, gapO + eps, 'k-'); hold on;
semilogy(tarray, gapA + eps, 'r-');
semilogy(tarray, gapB + eps, 'g-');
semilogy(tarray, gapC + eps, 'b-');
legend('pin O', 'pin A', 'pin B', 'pin C', 'Location', 'southeast');
ylabel('pin gap (m)');
title('Constraint drift');
grid on;
subplot(2, 1, 2)
plot(tarray, TE - TE(1), 'k-');
xlabel('t (s)');
ylabel('E(t) - E(0) (J)');
title('Total energy drift');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_checks.png'), 'Resolution', 200); end

% Plot: pin force magnitudes
figure('Name', 'Pin forces', 'Position', [100 100 700 350])
plot(tarray, hypot(R(1,:), R(2,:)), 'k-'); hold on;
plot(tarray, hypot(R(3,:), R(4,:)), 'r-');
plot(tarray, hypot(R(5,:), R(6,:)), 'g-');
plot(tarray, hypot(R(7,:), R(8,:)), 'b-');
legend('|R_O|', '|R_A|', '|R_B|', '|R_C|', 'Location', 'northeast');
xlabel('t (s)');
ylabel('force (N)');
title('Pin reaction magnitudes');
grid on;
if saveFigs, exportgraphics(gcf, fullfile(imgDir, 'DAE_forces.png'), 'Resolution', 200); end

% Animation
figure('Name', 'Animation');

plot([rO(1) rC(1)], [rO(2) rC(2)], 'k--', 'LineWidth', 1); hold on;   % ground link
trajB  = plot(xB2(1), yB2(1), 'b-');
trajG2 = plot(xG2(1), yG2(1), 'm-');
link1 = plot([xO1(1) xA1(1)], [yO1(1) yA1(1)], 'r-', 'LineWidth', 4);
link2 = plot([xA2(1) xB2(1)], [yA2(1) yB2(1)], 'g-', 'LineWidth', 4);
link3 = plot([xC3(1) xB3(1)], [yC3(1) yB3(1)], 'b-', 'LineWidth', 4);
comData = plot([xG1(1) xG2(1) xG3(1)], [yG1(1) yG2(1) yG3(1)], 'ko', ...
               'MarkerSize', 6, 'MarkerFaceColor', 'y');
jointData = plot([xA1(1) xB2(1)], [yA1(1) yB2(1)], 'k.', 'MarkerSize', 25);
plot([rO(1) rC(1)], [rO(2) rC(2)], 'k^', 'MarkerSize', 10, 'MarkerFaceColor', 'k');
text(rO(1), rO(2) - 0.25, 'O', 'HorizontalAlignment', 'center');
text(rC(1), rC(2) - 0.25, 'C', 'HorizontalAlignment', 'center');
timeText = title('t = 0.00 s');

legend([trajB trajG2 link1 link2 link3 comData], ...
       'B path', 'G_2 path', 'link 1', 'link 2', 'link 3', 'G_1, G_2, G_3', ...
       'Location', 'eastoutside');
xlabel('x (m)');
ylabel('y (m)');
grid on;
axis equal;
axis(axisLims);

tic;
t = 0;
while t <= tf
    n = find(tarray <= t, 1, "last");
    if ~isempty(n)
        trajB.XData  = xB2(1:n);  trajB.YData  = yB2(1:n);
        trajG2.XData = xG2(1:n);  trajG2.YData = yG2(1:n);
        % each bar drawn from its own CoM and angle: G -/+ (L/2) e(theta)
        link1.XData = xG1(n) + [-1 1] * (L1/2) * cos(th1(n));
        link1.YData = yG1(n) + [-1 1] * (L1/2) * sin(th1(n));
        link2.XData = xG2(n) + [-1 1] * (L2/2) * cos(th2(n));
        link2.YData = yG2(n) + [-1 1] * (L2/2) * sin(th2(n));
        link3.XData = xG3(n) + [-1 1] * (L3/2) * cos(th3(n));
        link3.YData = yG3(n) + [-1 1] * (L3/2) * sin(th3(n));
        comData.XData = [xG1(n) xG2(n) xG3(n)];
        comData.YData = [yG1(n) yG2(n) yG3(n)];
        jointData.XData = [xA1(n) xB2(n)];
        jointData.YData = [yA1(n) yB2(n)];
        timeText.String = sprintf('t = %.2f s', tarray(n));
    end

    drawnow limitrate;
    t = toc * speedupFactor;
end
