clc; close all; clear;

%%% One Skate Problem Derivation using NE (maximal) == DAE (maximal)
%%% Rigid object (m, I about G) on a frictionless plane, no gravity.
%%% One skate S fixed to the object: at body coords (dSx, dSy) from G,
%%% pointing at angle thetaS relative to the body x-axis.
%%%
%%% states:   xG, yG, theta (+ rates)
%%% unknowns: xGddot, yGddot, thddot, N              => 4
%%% eqns:     LMB (2), AMB/G (1), d/dt(vS . nS = 0) (1) => 4

syms m I t real;
syms xG xGdot xGddot yG yGdot yGddot real;
syms th thdot thddot real;
syms dSx dSy thetaS real;

% Unit Vectors
ihat = [1;0;0]; jhat=[0;1;0]; khat=cross(ihat, jhat);
e1hat = cos(th) * ihat + sin(th) * jhat;              % body x-axis
e2hat = -sin(th) * ihat + cos(th) * jhat;             % body y-axis
lambdaS = cos(th + thetaS) * ihat + sin(th + thetaS) * jhat;   % along skate
nS      = -sin(th + thetaS) * ihat + cos(th + thetaS) * jhat;  % normal to skate

%%% Kinamatics
% Position Vectors
rG   = xG * ihat + yG * jhat;
rS_G = dSx * e1hat + dSy * e2hat;   % rotates with the body
rS   = rG + rS_G;

% Velocities
omega = thdot * khat;
omegadot = thddot * khat;

vG = xGdot * ihat + yGdot * jhat;
vS = vG + cross(omega, rS_G);

% Accels
aG = xGddot * ihat + yGddot * jhat;
aS = aG + cross(omegadot, rS_G) + cross(omega, cross(omega, rS_G));


%%% Newton Euler
syms N real;

% LMB (two scalar equations)
LMB = N*nS - m*aG;
NE_LMB_x = dot(LMB, ihat) == 0;
NE_LMB_y = dot(LMB, jhat) == 0;

% AMB about G (k component)
NE_AMB = dot(cross(rS_G, N*nS) - I*thddot*khat, khat) == 0;

% Constraint (velocity level), differentiated once
q   = [xG; yG; th];
qdot  = [xGdot; yGdot; thdot];
qddot = [xGddot; yGddot; thddot];
C    = dot(vS, nS);
Cdot = jacobian(C, q)*qdot + jacobian(C, qdot)*qddot;
NE_Constraint = Cdot == 0;

eqns = [NE_LMB_x; NE_LMB_y; NE_AMB; NE_Constraint];
sol_NE  = solve(eqns, [xGddot, yGddot, thddot, N]);
sol_NE  = structfun(@simplify, sol_NE, 'UniformOutput', false)

%%% A * [xGddot; yGddot; thddot; N] = b  -> oneSkateAb.m
unknowns = [xGddot; yGddot; thddot; N];
[A, b] = equationsToMatrix(eqns, unknowns);
A = simplify(A);
b = simplify(b);

matlabFunction(A, b, ...
    'File',     'oneSkateAb', ...
    'Vars',     {th, xGdot, yGdot, thdot, m, I, dSx, dSy, thetaS}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'One skate DAE: A*[xGdd; yGdd; thdd; N] = b');


% %%% TODO - Lagrange
% Ek = 0.5 * m * dot(vG, vG) + 0.5 * I * thdot^2;
% Ep = 0;
% L = Ek - Ep;
%
% doLdoQ = jacobian(L, q)';
%
% doLdoQdot = jacobian(L, qdot)';
% ddtdoLdoQdot = jacobian(doLdoQdot, q) * qdot ...
%                + jacobian(doLdoQdot, qdot) * qddot ...
%                + jacobian(doLdoQdot, t);
%
% LEqn = ddtdoLdoQdot - doLdoQ == 0;
% sol_Lagrange = solve(LEqn, [xGddot, yGddot, thddot]);
% sol_Lagrange  = structfun(@simplify, sol_Lagrange, 'UniformOutput', false)
