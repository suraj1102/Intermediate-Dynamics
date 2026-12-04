clc; close all; clear;

%%% Two Skate Problem Derivation using NE (maximal) == DAE (maximal)
%%% Rigid object (m, I about G) on a frictionless plane, no gravity.
%%% Skate A at body coords (dAx, dAy) from G, at angle thetaA to the body x-axis.
%%% Skate B at body coords (dBx, dBy) from G, at angle thetaB to the body x-axis.
%%% (Excluded case: skates parallel AND both normal to line AB -> A singular.)
%%%
%%% states:   xG, yG, theta (+ rates)
%%% unknowns: xGddot, yGddot, thddot, NA, NB                        => 5
%%% eqns:     LMB (1),(2), AMB/G (3),
%%%           d/dt(vA . nA = 0) (4), d/dt(vB . nB = 0) (5)          => 5

syms m I t real;
syms xG xGdot xGddot yG yGdot yGddot real;
syms th thdot thddot real;
syms dAx dAy thetaA dBx dBy thetaB real;

% Unit Vectors
ihat = [1;0;0]; jhat=[0;1;0]; khat=cross(ihat, jhat);
e1hat = cos(th) * ihat + sin(th) * jhat;              % body x-axis
e2hat = -sin(th) * ihat + cos(th) * jhat;             % body y-axis
lambdaA = cos(th + thetaA) * ihat + sin(th + thetaA) * jhat;   % along skate A
nA      = -sin(th + thetaA) * ihat + cos(th + thetaA) * jhat;  % normal to skate A
lambdaB = cos(th + thetaB) * ihat + sin(th + thetaB) * jhat;   % along skate B
nB      = -sin(th + thetaB) * ihat + cos(th + thetaB) * jhat;  % normal to skate B

%%% Kinamatics
% Position Vectors
rG   = xG * ihat + yG * jhat;
rA_G = dAx * e1hat + dAy * e2hat;   % rotates with the body
rB_G = dBx * e1hat + dBy * e2hat;
rA   = rG + rA_G;
rB   = rG + rB_G;

% Velocities
omega = thdot * khat;
omegadot = thddot * khat;

vG = xGdot * ihat + yGdot * jhat;
vA = vG + cross(omega, rA_G);
vB = vG + cross(omega, rB_G);

% Accels
aG = xGddot * ihat + yGddot * jhat;
aA = aG + cross(omegadot, rA_G) + cross(omega, cross(omega, rA_G));
aB = aG + cross(omegadot, rB_G) + cross(omega, cross(omega, rB_G));


%%% Newton Euler
syms NA NB real;

% LMB (two scalar equations): NA nA + NB nB = m aG          (1), (2)
LMB = NA*nA + NB*nB - m*aG;
NE_LMB_x = dot(LMB, ihat) == 0;
NE_LMB_y = dot(LMB, jhat) == 0;

% AMB about G (k component): rA/G x NA nA + rB/G x NB nB = I thdd k   (3)
NE_AMB = dot(cross(rA_G, NA*nA) + cross(rB_G, NB*nB) - I*thddot*khat, khat) == 0;

% Constraints (velocity level), differentiated once           (4), (5)
q   = [xG; yG; th];
qdot  = [xGdot; yGdot; thdot];
qddot = [xGddot; yGddot; thddot];
CA    = dot(vA, nA);
CB    = dot(vB, nB);
CAdot = jacobian(CA, q)*qdot + jacobian(CA, qdot)*qddot;
CBdot = jacobian(CB, q)*qdot + jacobian(CB, qdot)*qddot;
NE_ConstraintA = CAdot == 0;
NE_ConstraintB = CBdot == 0;

eqns = [NE_LMB_x; NE_LMB_y; NE_AMB; NE_ConstraintA; NE_ConstraintB];
sol_NE  = solve(eqns, [xGddot, yGddot, thddot, NA, NB]);
sol_NE  = structfun(@simplify, sol_NE, 'UniformOutput', false)

% Sanity check: with both constraints satisfied the body cannot spin up,
% thddot should vanish (pure rotation about a fixed point at constant rate)
thddot_onConstraint = simplify(subs(sol_NE.thddot, ...
    solve([CA == 0, CB == 0], [xGdot, yGdot])))

%%% A * [xGddot; yGddot; thddot; NA; NB] = b  -> twoSkatesAb.m
unknowns = [xGddot; yGddot; thddot; NA; NB];
[A, b] = equationsToMatrix(eqns, unknowns);
A = simplify(A);
b = simplify(b);

matlabFunction(A, b, ...
    'File',     'twoSkatesAb', ...
    'Vars',     {th, xGdot, yGdot, thdot, m, I, ...
                 dAx, dAy, thetaA, dBx, dBy, thetaB}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Two skates DAE: A*[xGdd; yGdd; thdd; NA; NB] = b');
