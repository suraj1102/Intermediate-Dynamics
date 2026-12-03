clear; clc; close all;

%%% EoM for double pendulum with rods with mass (AMB / Newton-Euler)
%%% params: m1,m2, l1,l2, d1,d2, I1,I2, g
%%%   d_i = distance from rod i's proximal pin to its CoM G_i
%%%   I_i = moment of inertia of rod i about its CoM G_i
%%% points: fixed point: O, elbow: E, tip: P
%%% coordinates: i towards right, j is up. theta1, theta2 absolute, measured from -j.
%%% AMB/O rods 1+2 and AMB/E rod 2 -> 2 ODEs in theta

syms t real;
syms m1 m2 l1 l2 d1 d2 I1 I2 g positive;
syms theta1(t) theta2(t);

% Unit Vectors
i_hat = [1; 0; 0];
j_hat = [0; 1; 0];
k_hat = [0; 0; 1];

Er1 = sin(theta1) * i_hat - cos(theta1) * j_hat;
Er2 = sin(theta2) * i_hat - cos(theta2) * j_hat;

% Position Vectors
rG1_O = d1 * Er1;
rE_O  = l1 * Er1;
rG2_E = d2 * Er2;
rG2_O = rE_O + rG2_E;

% Accelerations
aG1_F = diff(rG1_O, t, 2);
aG2_F = diff(rG2_O, t, 2);
alpha1 = diff(theta1, t, 2) * k_hat;
alpha2 = diff(theta2, t, 2) * k_hat;

% Known Forces
weight1 = m1 * g * (-j_hat);
weight2 = m2 * g * (-j_hat);

% AMB/O whole system
M_O  = cross(rG1_O, weight1) + cross(rG2_O, weight2);
dH_O = cross(rG1_O, aG1_F) * m1 + I1 * alpha1 + cross(rG2_O, aG2_F) * m2 + I2 * alpha2;

% AMB/E rod 2
M_E  = cross(rG2_E, weight2);
dH_E = cross(rG2_E, aG2_F) * m2 + I2 * alpha2;

eqO = formula(M_O - dH_O);
eqE = formula(M_E - dH_E);

%%% replace time dep functions as solve and A\b can't handle them.
syms th1 th2 th1d th2d th1dd th2dd real
old = [diff(theta1,t,2), diff(theta2,t,2), diff(theta1,t), diff(theta2,t), theta1, theta2];
new = [th1dd,            th2dd,            th1d,           th2d,           th1,    th2   ];
eqs = subs([eqO(3); eqE(3)], old, new);

[A, b] = equationsToMatrix(eqs, [th1dd; th2dd]);

matlabFunction(simplify(A), simplify(b), ...
    'File',     'doublePendMassNEAb', ...
    'Vars',     {th1, th2, th1d, th2d, m1, m2, l1, l2, d1, d2, I1, I2, g}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Double pendulum NE (rods with mass): A(q)*qdd = b(q,qd)');
