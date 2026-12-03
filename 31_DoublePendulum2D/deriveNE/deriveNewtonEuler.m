clear; clc; close all;

%%% EoM for double pendulum
%%% params: m1,m2,l1,l2,d1,d2,I1,I2,g - inertia about CoM
%%% points: fixed point: O, elbow: E
%%% coordinates: i towards right, j is up. theta1, theta2 measured with -j.

syms t real;
syms m1 m2 l1 l2 g positive;
syms theta1(t) theta2(t);

% Unit Vectors
i_hat = [1; 0; 0];
j_hat = [0; 1; 0];
k_hat = [0; 0; 1];

Er1 = sin(theta1) * i_hat - cos(theta1) * j_hat;
Er2 = sin(theta2) * i_hat - cos(theta2) * j_hat;
Et1 = cross(k_hat, Er1);
Et2 = cross(k_hat, Er2);

% Position Vectors
r1_O = l1 * Er1;
r2_E = l2 * Er2;
r2_O = r1_O + r2_E;

% Accelerations
a1_F = diff(r1_O, t, 2);
a2_F = diff(r2_O, t ,2);

% Known Forces
weight1 = m1 * g * (-j_hat);
weight2 = m2 * g * (-j_hat);

% AMB/O whole system
M_O = cross(r1_O, weight1) + cross(r2_O, weight2);
dH_O = cross(r1_O, a1_F) * m1 + cross(r2_O, a2_F) * m2;

% AMB/E link 2
M_E = cross(r2_E, weight2);
dH_E = cross(r2_E, a2_F) * m2;

% Setup equations to solve
eq1 = simplify((M_O - dH_O));
eq2 = simplify((M_E - dH_E));

%%% replace time dep functions as solve and A\b can't handle them.
syms th1 th2 th1d th2d th1dd th2dd real
old = [diff(theta1,t,2), diff(theta2,t,2), diff(theta1,t), diff(theta2,t), theta1, theta2];
new = [th1dd,            th2dd,            th1d,           th2d,           th1,    th2   ];
eqs = subs([eq1; eq2], old, new);

[A, b] = equationsToMatrix(eqs, [th1dd; th2dd]);
qdd = simplify(A \ b);

matlabFunction(A, b, ...
    'File',     'doublePendNEAb', ...
    'Vars',     {th1, th2, th1d, th2d, m1, m2, l1, l2, g}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Double pendulum: A(q)*qdd = b(q,qd)');
