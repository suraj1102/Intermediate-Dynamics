%% Solution for P33. (a) 
% For a frictionless point-mass bead sliding on a rigid wire on the curve
% y= cx2 with gravity in the−y direction, find the equation of motion.
% Derive the equations of motion using the x axis as the generalized
% coordinate. Check that this agrees with the Newton-Euler approach.


close all; clear; clc;

syms t m g c real; 
syms x xdot xddot real;

ihat = [1;0;0]; jhat = [0;1;0]; khat = [0;0;1];

y = c * x^2;
ydot = jacobian(y, x) * xdot + jacobian(y, t);
yddot = jacobian(ydot, x)*xdot + jacobian(ydot, xdot)*xddot + jacobian(ydot, t);


v = xdot*ihat + ydot*jhat;
a = xddot*ihat + yddot*jhat;
et = v / norm(v);


% LMB dotted with et
% {N en_hat - mg jhat = ma} . et_hat
eqn = -m*g*dot(jhat, et) == m * dot(a, et);
xddot_newtonEuler_solution = simplify(solve(eqn, xddot))

% Lagrang Equations
Ek = 0.5 * m * dot(v, v);
Ep = m*g*y;
L = Ek - Ep;

doLdoX = jacobian(L, x);
doLdoXdot = jacobian(L, xdot);
ddtDoLdoXdot = jacobian(doLdoXdot, x) * xdot ...
              + jacobian(doLdoXdot, xdot) * xddot ...
              + jacobian(doLdoXdot, t);

LEqn = ddtDoLdoXdot - doLdoX == 0;
xddot_lagrange_solution = simplify(solve(LEqn, xddot))

are_equations_same = isAlways(xddot_newtonEuler_solution == xddot_lagrange_solution);
if are_equations_same
    disp("Both methods yield same equations.");
else
    disp("Both methods DO NOT yield same equations.")
end



