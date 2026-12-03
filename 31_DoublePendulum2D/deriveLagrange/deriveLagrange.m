clear; clc; close all;

%%% EoM for double pendulum with rods with mass, using Lagrange's equations
%%% params: m1,m2, l1,l2, d1,d2, I1,I2, g
%%%   d_i = distance from rod i's proximal pin to its CoM G_i
%%%   I_i = moment of inertia of rod i about its CoM G_i
%%% points: fixed point: O, elbow: E, tip: P
%%% coordinates: i towards right, j is up. theta1, theta2 absolute, measured from -j.

% Variables
syms t real; 
syms d1 l1 d2 l2 m1 m2 I1 I2 g real;
syms th1 th2 th1dot th2dot th1ddot th2ddot real;

% Useful Lists
ths = [th1, th2]';
thdots = [th1dot, th2dot]';
thddots = [th1ddot, th2ddot]';

% Unit Vectors
ihat = [1 0 0]'; jhat = [0 1 0]'; khat = cross(ihat, jhat);

er1 = sin(th1) * ihat - cos(th1) * jhat;
er2 = sin(th2) * ihat - cos(th2) * jhat;
eth1 = cross(khat, er1);
eth2 = cross(khat, er2);

% Position Vectors
rG1_O = d1 * er1; 
rE_O = l1 * er1;
rG2_E = d2 * er2;
rG2_O = rE_O + rG2_E;

% Velocities of Varius Points
omega1_vec = th1dot * khat;
omega2_vec = th2dot * khat;

vG1 = cross(omega1_vec, rG1_O);
vE = cross(omega1_vec, rE_O);
vG2_E = cross(omega2_vec, rG2_E);
vG2 = vE + vG2_E;

% Energy
Ep = -(-m1*g*rG1_O(2) -m2*g*rG2_O(2)); % - sign because theta is 
% with -j and j points up. so the Ep was coming to be positive at th1=0 
% without the - sign.
Ek = 0.5 * m1 * dot(vG1, vG1) + 0.5 * I1 * th1dot^2 ...
    + 0.5 * m2 * dot(vG2, vG2) + 0.5 * I2 * th2dot^2;

% Lagrangian
L = Ek - Ep;
doLdoThs = jacobian(L, ths)';
doLdoThdots = jacobian(L, thdots)';

ddtdoLdoThdots = jacobian(doLdoThdots, ths) * thdots...
               + jacobian(doLdoThdots, thdots) * thddots ...
               + jacobian(doLdoThdots, t); % this term is 0 for this case.

lagrangeEqLHS = ddtdoLdoThdots - doLdoThs;

% Solve
[M, b] = equationsToMatrix(lagrangeEqLHS, thddots);
M = simplify(M)
b = simplify(b)

matlabFunction(M, b, ...
    'File',     'doublePendLagrangeMb', ...
    'Vars',     {th1, th2, th1dot, th2dot, m1, m2, l1, l2, d1, d2, I1, I2, g}, ...
    'Outputs',  {'M', 'b'}, ...
    'Comments', 'Double pendulum Lagrange (rods with mass): M(q)*qdd = b(q,qd)');


