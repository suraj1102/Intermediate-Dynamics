clear; clc; close all;

%%% DAE for triple pendulum with rods with mass
%%% params: m1,m2,m3, l1,l2,l3, d1,d2,d3, I1,I2,I3, g
%%%   d_i = distance from rod i's proximal pin to its CoM G_i
%%%   I_i = moment of inertia of rod i about its CoM G_i
%%% points: fixed point: O, elbow: E, wrist: W, tip: D
%%% coordinates: i towards right, j is up. theta_i absolute, measured from -j.
%%%
%%% states:   xG1 yG1 th1 xG2 yG2 th2 xG3 yG3 th3 (+ rates)
%%% unknowns: aG1, aG2, aG3 (6), th1dd, th2dd, th3dd (3),
%%%           R_O, R_E, R_W (6)                                   => 15
%%% eqns:     LMB rods 1,2,3 (6), AMB/G1, AMB/G2, AMB/G3 (3),
%%%           pins O, E, W (2 each = 6)                           => 15
%%% R_O = ground on rod 1, R_E = rod 1 on rod 2, R_W = rod 2 on rod 3.

syms t real;
syms m1 m2 m3 l1 l2 l3 d1 d2 d3 I1 I2 I3 g positive;
syms xG1(t) yG1(t) theta1(t) xG2(t) yG2(t) theta2(t) xG3(t) yG3(t) theta3(t);

% Unit Vectors
i_hat = [1; 0; 0];
j_hat = [0; 1; 0];
k_hat = [0; 0; 1];

Er1 = sin(theta1) * i_hat - cos(theta1) * j_hat;
Er2 = sin(theta2) * i_hat - cos(theta2) * j_hat;
Er3 = sin(theta3) * i_hat - cos(theta3) * j_hat;

% Position Vectors (CoMs are independent coordinates here)
rG1 = xG1 * i_hat + yG1 * j_hat;
rG2 = xG2 * i_hat + yG2 * j_hat;
rG3 = xG3 * i_hat + yG3 * j_hat;

rO_G1 = -d1 * Er1;          % pin O seen from G1
rE_G1 = (l1 - d1) * Er1;    % pin E seen from G1
rE_G2 = -d2 * Er2;          % pin E seen from G2
rW_G2 = (l2 - d2) * Er2;    % pin W seen from G2
rW_G3 = -d3 * Er3;          % pin W seen from G3

% Unknowns
syms aG1x aG1y aG2x aG2y aG3x aG3y th1dd th2dd th3dd ...
     ROx ROy REx REy RWx RWy real
aG1 = [aG1x; aG1y; 0];
aG2 = [aG2x; aG2y; 0];
aG3 = [aG3x; aG3y; 0];
R_O = [ROx; ROy; 0];
R_E = [REx; REy; 0];
R_W = [RWx; RWy; 0];

% Known Forces
weight1 = m1 * g * (-j_hat);
weight2 = m2 * g * (-j_hat);
weight3 = m3 * g * (-j_hat);

% LMB on each rod
LMB1 = R_O - R_E + weight1 - m1 * aG1;
LMB2 = R_E - R_W + weight2 - m2 * aG2;
LMB3 = R_W + weight3 - m3 * aG3;

% AMB/G on each rod
AMB1 = cross(rO_G1, R_O) + cross(rE_G1, -R_E) - I1 * th1dd * k_hat;
AMB2 = cross(rE_G2, R_E) + cross(rW_G2, -R_W) - I2 * th2dd * k_hat;
AMB3 = cross(rW_G3, R_W) - I3 * th3dd * k_hat;

% Pin constraints (position level), then differentiate twice
C_O = rG1 + rO_G1;                      % = 0, O fixed at origin
C_E = (rG1 + rE_G1) - (rG2 + rE_G2);    % = 0, E shared by rods 1, 2
C_W = (rG2 + rW_G2) - (rG3 + rW_G3);    % = 0, W shared by rods 2, 3
Cdd_O = diff(C_O, t, 2);
Cdd_E = diff(C_E, t, 2);
Cdd_W = diff(C_W, t, 2);

%%% replace time dep functions as solve and A\b can't handle them.
syms xg1 yg1 th1 xg2 yg2 th2 xg3 yg3 th3 real
syms xg1d yg1d th1d xg2d yg2d th2d xg3d yg3d th3d real
old = [diff(xG1,t,2), diff(yG1,t,2), diff(theta1,t,2), ...
       diff(xG2,t,2), diff(yG2,t,2), diff(theta2,t,2), ...
       diff(xG3,t,2), diff(yG3,t,2), diff(theta3,t,2), ...
       diff(xG1,t),   diff(yG1,t),   diff(theta1,t),   ...
       diff(xG2,t),   diff(yG2,t),   diff(theta2,t),   ...
       diff(xG3,t),   diff(yG3,t),   diff(theta3,t),   ...
       xG1, yG1, theta1, xG2, yG2, theta2, xG3, yG3, theta3];
new = [aG1x, aG1y, th1dd, aG2x, aG2y, th2dd, aG3x, aG3y, th3dd, ...
       xg1d, yg1d, th1d, xg2d, yg2d, th2d, xg3d, yg3d, th3d, ...
       xg1, yg1, th1, xg2, yg2, th2, xg3, yg3, th3];

LMB1 = formula(LMB1); LMB2 = formula(LMB2); LMB3 = formula(LMB3);
AMB1 = formula(AMB1); AMB2 = formula(AMB2); AMB3 = formula(AMB3);
Cdd_O = formula(Cdd_O); Cdd_E = formula(Cdd_E); Cdd_W = formula(Cdd_W);

eqs = [LMB1(1:2); LMB2(1:2); LMB3(1:2); ...
       AMB1(3); AMB2(3); AMB3(3); ...
       Cdd_O(1:2); Cdd_E(1:2); Cdd_W(1:2)];
eqs = subs(eqs, old, new);

unknowns = [aG1x; aG1y; aG2x; aG2y; aG3x; aG3y; th1dd; th2dd; th3dd; ...
            ROx; ROy; REx; REy; RWx; RWy];
[A, b] = equationsToMatrix(eqs, unknowns);
A = simplify(A);
b = simplify(b);

matlabFunction(A, b, ...
    'File',     'triplePendDAEAb', ...
    'Vars',     {th1, th2, th3, th1d, th2d, th3d, ...
                 m1, m2, m3, l1, l2, l3, d1, d2, d3, I1, I2, I3, g}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Triple pendulum DAE (rods with mass): A*[aG;thdd;R_O;R_E;R_W] = b');
