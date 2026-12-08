clear; clc; close all;

%%% DAE for a four-bar linkage with rods that have mass (P43)
%%% params: m1,m2,m3, L0,L1,L2,L3, I1,I2,I3, g
%%%   L0 = ground link |OC|, L1 = |OA| (link 1), L2 = |AB| (link 2), L3 = |CB| (link 3)
%%%   uniform rods: G_i at the midpoint, I_i about G_i
%%% points: ground pins O (origin) and C = (L0, 0); moving pins A, B
%%% coordinates: i to the right, j up. theta_i absolute, CCW from +i.
%%%   link 1 points O -> A, link 2 points A -> B, link 3 points C -> B
%%%
%%% states:   xG1 yG1 th1 xG2 yG2 th2 xG3 yG3 th3 (+ rates)
%%% unknowns: aG1, aG2, aG3 (6), th1dd, th2dd, th3dd (3),
%%%           R_O, R_A, R_B, R_C (8)                                  => 17
%%% eqns:     LMB links 1,2,3 (6), AMB/G1, AMB/G2, AMB/G3 (3),
%%%           pins O, A, B, C (2 each = 8)                            => 17
%%% R_O = ground on link 1, R_A = link 1 on link 2 (so -R_A on link 1),
%%% R_B = link 2 on link 3 (so -R_B on link 2), R_C = ground on link 3.

syms t real;
syms m1 m2 m3 L0 L1 L2 L3 I1 I2 I3 g positive;
syms xG1(t) yG1(t) theta1(t) xG2(t) yG2(t) theta2(t) xG3(t) yG3(t) theta3(t);

% Unit Vectors
i_hat = [1; 0; 0];
j_hat = [0; 1; 0];
k_hat = [0; 0; 1];

e1 = cos(theta1) * i_hat + sin(theta1) * j_hat;
e2 = cos(theta2) * i_hat + sin(theta2) * j_hat;
e3 = cos(theta3) * i_hat + sin(theta3) * j_hat;

% Position Vectors (CoMs are independent coordinates here)
rG1 = xG1 * i_hat + yG1 * j_hat;
rG2 = xG2 * i_hat + yG2 * j_hat;
rG3 = xG3 * i_hat + yG3 * j_hat;
rO  = 0 * i_hat;            % ground pin O at origin
rC  = L0 * i_hat;           % ground pin C

rO_G1 = -(L1/2) * e1;       % pin O seen from G1
rA_G1 =  (L1/2) * e1;       % pin A seen from G1
rA_G2 = -(L2/2) * e2;       % pin A seen from G2
rB_G2 =  (L2/2) * e2;       % pin B seen from G2
rC_G3 = -(L3/2) * e3;       % pin C seen from G3
rB_G3 =  (L3/2) * e3;       % pin B seen from G3

% Unknowns
syms aG1x aG1y aG2x aG2y aG3x aG3y th1dd th2dd th3dd ...
     ROx ROy RAx RAy RBx RBy RCx RCy real
aG1 = [aG1x; aG1y; 0];
aG2 = [aG2x; aG2y; 0];
aG3 = [aG3x; aG3y; 0];
R_O = [ROx; ROy; 0];
R_A = [RAx; RAy; 0];
R_B = [RBx; RBy; 0];
R_C = [RCx; RCy; 0];

% Known Forces
weight1 = m1 * g * (-j_hat);
weight2 = m2 * g * (-j_hat);
weight3 = m3 * g * (-j_hat);

% LMB on each link
LMB1 = R_O - R_A + weight1 - m1 * aG1;
LMB2 = R_A - R_B + weight2 - m2 * aG2;
LMB3 = R_B + R_C + weight3 - m3 * aG3;

% AMB/G on each link
AMB1 = cross(rO_G1, R_O) + cross(rA_G1, -R_A) - I1 * th1dd * k_hat;
AMB2 = cross(rA_G2, R_A) + cross(rB_G2, -R_B) - I2 * th2dd * k_hat;
AMB3 = cross(rC_G3, R_C) + cross(rB_G3,  R_B) - I3 * th3dd * k_hat;

% Pin constraints (position level), then differentiate twice
C_O = (rG1 + rO_G1) - rO;                 % = 0, link 1 pinned to ground at O
C_A = (rG1 + rA_G1) - (rG2 + rA_G2);      % = 0, A shared by links 1, 2
C_B = (rG2 + rB_G2) - (rG3 + rB_G3);      % = 0, B shared by links 2, 3
C_C = (rG3 + rC_G3) - rC;                 % = 0, link 3 pinned to ground at C
Cdd_O = diff(C_O, t, 2);
Cdd_A = diff(C_A, t, 2);
Cdd_B = diff(C_B, t, 2);
Cdd_C = diff(C_C, t, 2);

%%% replace time dep functions as solve and A\b can't handle them.
syms xg1 yg1 th1 xg2 yg2 th2 xg3 yg3 th3 real
syms xg1d yg1d th1d xg2d yg2d th2d xg3d yg3d th3d real
old = [diff(xG1,t,2), diff(yG1,t,2), diff(theta1,t,2), ...
       diff(xG2,t,2), diff(yG2,t,2), diff(theta2,t,2), ...
       diff(xG3,t,2), diff(yG3,t,2), diff(theta3,t,2), ...
       diff(xG1,t),   diff(yG1,t),   diff(theta1,t),   ...
       diff(xG2,t),   diff(yG2,t),   diff(theta2,t),   ...
       diff(xG3,t),   diff(yG3,t),   diff(theta3,t),   ...
       xG1, yG1, theta1, xG2, yG2, theta2, xG3, yG3, theta3];
new = [aG1x, aG1y, th1dd, aG2x, aG2y, th2dd, aG3x, aG3y, th3dd, ...
       xg1d, yg1d, th1d, xg2d, yg2d, th2d, xg3d, yg3d, th3d, ...
       xg1, yg1, th1, xg2, yg2, th2, xg3, yg3, th3];

LMB1 = formula(LMB1); LMB2 = formula(LMB2); LMB3 = formula(LMB3);
AMB1 = formula(AMB1); AMB2 = formula(AMB2); AMB3 = formula(AMB3);
Cdd_O = formula(Cdd_O); Cdd_A = formula(Cdd_A);
Cdd_B = formula(Cdd_B); Cdd_C = formula(Cdd_C);

eqs = [LMB1(1:2); LMB2(1:2); LMB3(1:2); ...          % 6
       AMB1(3); AMB2(3); AMB3(3); ...                % 3
       Cdd_O(1:2); Cdd_A(1:2); Cdd_B(1:2); Cdd_C(1:2)];   % 8  => 17
eqs = subs(eqs, old, new);

unknowns = [aG1x; aG1y; aG2x; aG2y; aG3x; aG3y; th1dd; th2dd; th3dd; ...
            ROx; ROy; RAx; RAy; RBx; RBy; RCx; RCy];
[A, b] = equationsToMatrix(eqs, unknowns);
A = simplify(A);
b = simplify(b);

fprintf('A is %dx%d, b is %dx1\n', size(A, 1), size(A, 2), numel(b));

matlabFunction(A, b, ...
    'File',     'fourBarDAEAb', ...
    'Vars',     {th1, th2, th3, th1d, th2d, th3d, ...
                 m1, m2, m3, L1, L2, L3, I1, I2, I3, g}, ...
    'Outputs',  {'A', 'b'}, ...
    'Comments', 'Four-bar DAE: A*[aG1;aG2;aG3;thdd;R_O;R_A;R_B;R_C] = b');
