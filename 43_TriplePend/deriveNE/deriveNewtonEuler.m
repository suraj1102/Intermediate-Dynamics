clear; clc; close all;

%%% EoM for triple pendulum with rods with mass
%%% params: m1,m2,m3, l1,l2,l3, d1,d2,d3, I1,I2,I3, g
%%%   d_i = distance from rod i's proximal pin to its CoM G_i
%%%   I_i = moment of inertia of rod i about its CoM G_i
%%% points: fixed point: O, elbow: E, wrist: W, tip: D
%%% coordinates: i towards right, j is up. theta1, theta2, theta3 are
%%%              absolute angles measured from -j (so omega_i = thetai_dot k).

syms t real;
syms m1 m2 m3 l1 l2 l3 d1 d2 d3 I1 I2 I3 g positive;
syms theta1(t) theta2(t) theta3(t);

% Unit Vectors
i_hat = [1; 0; 0];
j_hat = [0; 1; 0];
k_hat = [0; 0; 1];

Er1 = sin(theta1) * i_hat - cos(theta1) * j_hat;
Er2 = sin(theta2) * i_hat - cos(theta2) * j_hat;
Er3 = sin(theta3) * i_hat - cos(theta3) * j_hat;

% Position Vectors
rE_O  = l1 * Er1;
rW_E  = l2 * Er2;
rW_O  = rE_O + rW_E;

rG1_O = d1 * Er1;
rG2_E = d2 * Er2;
rG2_O = rE_O + rG2_E;
rG3_W = d3 * Er3;
rG3_E = rW_E + rG3_W;
rG3_O = rW_O + rG3_W;

% Accelerations of CoMs (absolute, wrt F)
aG1_F = diff(rG1_O, t, 2);
aG2_F = diff(rG2_O, t, 2);
aG3_F = diff(rG3_O, t, 2);

% Angular accelerations
alpha1 = diff(theta1, t, 2) * k_hat;
alpha2 = diff(theta2, t, 2) * k_hat;
alpha3 = diff(theta3, t, 2) * k_hat;

% Known Forces
weight1 = m1 * g * (-j_hat);
weight2 = m2 * g * (-j_hat);
weight3 = m3 * g * (-j_hat);

% AMB/O whole system (rods 1+2+3)
M_O  = cross(rG1_O, weight1) + cross(rG2_O, weight2) + cross(rG3_O, weight3);
dH_O = cross(rG1_O, aG1_F) * m1 + I1 * alpha1 ...
     + cross(rG2_O, aG2_F) * m2 + I2 * alpha2 ...
     + cross(rG3_O, aG3_F) * m3 + I3 * alpha3;

% AMB/E rods 2+3 (E moves, but r x m a_F form with absolute a is valid)
M_E  = cross(rG2_E, weight2) + cross(rG3_E, weight3);
dH_E = cross(rG2_E, aG2_F) * m2 + I2 * alpha2 ...
     + cross(rG3_E, aG3_F) * m3 + I3 * alpha3;

% AMB/W rod 3
M_W  = cross(rG3_W, weight3);
dH_W = cross(rG3_W, aG3_F) * m3 + I3 * alpha3;

% Setup equations to solve (planar => only k component is non-trivial)
%%% formula() turns the symfun into a plain sym vector so (3) picks the k
%%% component (on a symfun, (3) would instead evaluate it at t = 3).
eqO = formula(M_O - dH_O);
eqE = formula(M_E - dH_E);
eqW = formula(M_W - dH_W);
eq1 = simplify(eqO(3));
eq2 = simplify(eqE(3));
eq3 = simplify(eqW(3));

%%% replace time dep functions as solve and A\b can't handle them.
syms th1 th2 th3 th1d th2d th3d th1dd th2dd th3dd real
old = [diff(theta1,t,2), diff(theta2,t,2), diff(theta3,t,2), ...
       diff(theta1,t),   diff(theta2,t),   diff(theta3,t),   ...
       theta1,           theta2,           theta3];
new = [th1dd, th2dd, th3dd, th1d, th2d, th3d, th1, th2, th3];
eqs = subs([eq1; eq2; eq3], old, new);

[A, b] = equationsToMatrix(eqs, [th1dd; th2dd; th3dd]);
A = simplify(A);
b = simplify(b);

matlabFunction(A, b, ...
    'File',     'triplePendNEAb', ...
    'Vars',     {th1, th2, th3, th1d, th2d, th3d, ...
                 m1, m2, m3, l1, l2, l3, d1, d2, d3, I1, I2, I3, g}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Triple pendulum (rods with mass): A(q)*qdd = b(q,qd)');
