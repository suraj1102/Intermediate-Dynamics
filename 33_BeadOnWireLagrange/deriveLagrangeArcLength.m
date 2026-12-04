%% Solution for P33. (b)
% A curve in the xy plane is described by the following equation: y= cs^2
% where s is arc-length along the curve y=cs^2, starting at x=y=0 (x is
% only defined implicitly on this curve, using the equation ds= sqrt((dx)^2
% + (dy)^2). A bead slides on that wire with gravity. Use Lagrange
% equations to find the EoM.

close all; clear; clc;
syms m g c real
syms s sdot sddot real

ddt = @(f) jacobian(f, s)*sdot + jacobian(f, sdot)*sddot;

y = c*s^2;

% Lagrange - speed along the wire is sdot because s is arc length
Ek = 0.5*m*sdot^2;
Ep = m*g*y;
L  = Ek - Ep;

LEqn = ddt(jacobian(L, sdot)) - jacobian(L, s) == 0;
sddot_lagrange_solution = simplify(solve(LEqn, sddot))

% Newton-Euler check: tangential component of LMB
% m*sddot = (gravity) . et,  where et = dr/ds and jhat . et = dy/ds
NEqn = m*sddot == -m*g*jacobian(y, s);
sddot_newtonEuler_solution = simplify(solve(NEqn, sddot))

are_equations_same = isAlways(sddot_newtonEuler_solution == sddot_lagrange_solution);
if are_equations_same
    disp("Both methods yield same equations.");
else
    disp("Both methods DO NOT yield same equations.")
end


