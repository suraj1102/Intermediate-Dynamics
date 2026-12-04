clear; clc; close all;

%%% EoM for triple pendulum with rods with mass, using Lagrange's equations
%%% params: m1,m2,m3, l1,l2,l3, d1,d2,d3, I1,I2,I3, g
%%%   d_i = distance from rod i's proximal pin to its CoM G_i
%%%   I_i = moment of inertia of rod i about its CoM G_i
%%% points: fixed point: O, elbow: E, wrist: W, tip: D
%%% coordinates: i towards right, j is up. theta_i absolute, measured from -j.

% Variables
syms t real; 
syms d1 l1 d2 l2 d3 l3 m1 m2 m3 I1 I2 I3 g real;
syms th1 th2 th3 th1dot th2dot th3dot th1ddot th2ddot th3ddot real;

% Useful Lists
ths = [th1, th2, th3]';
thdots = [th1dot, th2dot, th3dot]';
thddots = [th1ddot, th2ddot, th3ddot]';

% Unit Vectors
ihat = [1 0 0]'; jhat = [0 1 0]'; khat = cross(ihat, jhat);

er1 = sin(th1) * ihat - cos(th1) * jhat;
er2 = sin(th2) * ihat - cos(th2) * jhat;
er3 = sin(th3) * ihat - cos(th3) * jhat;
eth1 = cross(khat, er1);
eth2 = cross(khat, er2);
eth3 = cross(khat, er3);

% Position Vectors
rG1_O = d1 * er1; 
rE_O  = l1 * er1;
rG2_E = d2 * er2;
rG2_O = rE_O + rG2_E;
rW_E = l2 * er2;
rW_O  = rE_O + rW_E;
rG3_W = d3 * er3;
rG3_O = rW_O + rG3_W;



% Velocities of Varius Points
omega1_vec = th1dot * khat;
omega2_vec = th2dot * khat;
omega3_vec = th3dot * khat;

vG1 = cross(omega1_vec, rG1_O);

vE = cross(omega1_vec, rE_O);
vG2_E = cross(omega2_vec, rG2_E);
vG2 = vE + vG2_E;

vW = vE + cross(omega2_vec, rW_E);
vG3 = vW + cross(omega3_vec, rG3_W);

% Energy
Ep = -( ...
    -m1*g*rG1_O(2) ...
    -m2*g*rG2_O(2) ...
    -m3*g*rG3_O(2) ...
    ); % - sign because theta is 
% with -j and j points up. so the Ep was coming to be positive at th1=0 
% without the - sign.
Ek = 0.5 * m1 * dot(vG1, vG1) + 0.5 * I1 * th1dot^2 ...
    + 0.5 * m2 * dot(vG2, vG2) + 0.5 * I2 * th2dot^2 ...
    + 0.5 * m3 * dot(vG3, vG3) + 0.5 * I3 * th3dot^2;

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
    'File',     'triplePendLagrangeMb', ...
    'Vars',     {th1, th2, th3, th1dot, th2dot, th3dot, ...
                 m1, m2, m3, l1, l2, l3, d1, d2, d3, I1, I2, I3, g}, ...
    'Outputs',  {'M', 'b'}, ...
    'Comments', 'Triple pendulum Lagrange (rods with mass): M(q)*qdd = b(q,qd)');


