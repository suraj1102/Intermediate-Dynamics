clear; clc; close all;

%%% DAE for double pendulum with rods with mass
%%% params: m1,m2, l1,l2, d1,d2, I1,I2, g
%%%   d_i = distance from rod i's proximal pin to its CoM G_i
%%%   I_i = moment of inertia of rod i about its CoM G_i
%%% points: fixed point: O, elbow: E, tip: P
%%% coordinates: i towards right, j is up. theta1, theta2 absolute, measured from -j.
%%%
%%% states:   xG1 yG1 th1 xG2 yG2 th2 (+ rates)
%%% unknowns: aG1 (2), aG2 (2), th1dd, th2dd, R_O (2), R_E (2)   => 10
%%% eqns:     LMB rod 1, rod 2 (4), AMB/G1, AMB/G2 (2),
%%%           pin O (2), pin E (2)                               => 10
%%% R_O = force of ground on rod 1, R_E = force of rod 1 on rod 2.

syms t real;
syms m1 m2 l1 l2 d1 d2 I1 I2 g positive;
syms xG1(t) yG1(t) theta1(t) xG2(t) yG2(t) theta2(t);

% Unit Vectors
i_hat = [1; 0; 0];
j_hat = [0; 1; 0];
k_hat = [0; 0; 1];

Er1 = sin(theta1) * i_hat - cos(theta1) * j_hat;
Er2 = sin(theta2) * i_hat - cos(theta2) * j_hat;

% Position Vectors (CoMs are independent coordinates here)
rG1 = xG1 * i_hat + yG1 * j_hat;
rG2 = xG2 * i_hat + yG2 * j_hat;

rO_G1 = -d1 * Er1;          % pin O seen from G1
rE_G1 = (l1 - d1) * Er1;    % pin E seen from G1
rE_G2 = -d2 * Er2;          % pin E seen from G2

% Unknowns
syms aG1x aG1y aG2x aG2y th1dd th2dd ROx ROy REx REy real
aG1 = [aG1x; aG1y; 0];
aG2 = [aG2x; aG2y; 0];
R_O = [ROx; ROy; 0];
R_E = [REx; REy; 0];

% Known Forces
weight1 = m1 * g * (-j_hat);
weight2 = m2 * g * (-j_hat);

% LMB on each rod
LMB1 = R_O - R_E + weight1 - m1 * aG1;
LMB2 = R_E + weight2 - m2 * aG2;

% AMB/G on each rod
AMB1 = cross(rO_G1, R_O) + cross(rE_G1, -R_E) - I1 * th1dd * k_hat;
AMB2 = cross(rE_G2, R_E) - I2 * th2dd * k_hat;

% Pin constraints (position level), then differentiate twice
C_O = rG1 + rO_G1;                  % = 0, O fixed at origin
C_E = (rG1 + rE_G1) - (rG2 + rE_G2); % = 0, E shared by rods 1 and 2
Cdd_O = diff(C_O, t, 2);
Cdd_E = diff(C_E, t, 2);

%%% replace time dep functions as solve and A\b can't handle them.
syms xg1 yg1 th1 xg2 yg2 th2 xg1d yg1d th1d xg2d yg2d th2d real
old = [diff(xG1,t,2), diff(yG1,t,2), diff(theta1,t,2), ...
       diff(xG2,t,2), diff(yG2,t,2), diff(theta2,t,2), ...
       diff(xG1,t),   diff(yG1,t),   diff(theta1,t),   ...
       diff(xG2,t),   diff(yG2,t),   diff(theta2,t),   ...
       xG1, yG1, theta1, xG2, yG2, theta2];
new = [aG1x, aG1y, th1dd, aG2x, aG2y, th2dd, ...
       xg1d, yg1d, th1d, xg2d, yg2d, th2d, ...
       xg1, yg1, th1, xg2, yg2, th2];

LMB1 = formula(LMB1); LMB2 = formula(LMB2);
AMB1 = formula(AMB1); AMB2 = formula(AMB2);
Cdd_O = formula(Cdd_O); Cdd_E = formula(Cdd_E);

eqs = [LMB1(1:2); LMB2(1:2); AMB1(3); AMB2(3); Cdd_O(1:2); Cdd_E(1:2)];
eqs = subs(eqs, old, new);

unknowns = [aG1x; aG1y; aG2x; aG2y; th1dd; th2dd; ROx; ROy; REx; REy];
[A, b] = equationsToMatrix(eqs, unknowns);
A = simplify(A);
b = simplify(b);

matlabFunction(A, b, ...
    'File',     'doublePendDAEAb', ...
    'Vars',     {th1, th2, th1d, th2d, m1, m2, l1, l2, d1, d2, I1, I2, g}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Double pendulum DAE (rods with mass): A*[aG1;aG2;thdd;R_O;R_E] = b');
