function [odefun, yfun, xdd] = deriveBead(curve, p)
% DERIVEBEAD  Bead sliding (frictionless) on a curve y = f(x) under gravity.
%
%   [odefun, yfun, xdd] = deriveBead(curve, p)
%
%   curve : function handle @(x) ... giving y(x). May use symbolic params
%           whose names match fields of p (e.g. syms c; curve = @(x) c*x^2).
%   p     : struct of numeric parameter values. Must contain g and m,
%           plus every symbolic parameter used in curve.
%
%   odefun : @(t,Y) for ode45, Y = [x; xdot]  (uses generated beadRHS.m)
%   yfun   : @(x) numeric curve y(x), vectorized, for plotting
%   xdd    : symbolic equation  xddot == ...  (for inspection)

    syms x(t)
    g = sym('g', 'real');
    m = sym('m', 'real');

    % kinematics
    y     = curve(x);
    xdot  = diff(x, t);   ydot  = diff(y, t);
    xddot = diff(x, t, 2); yddot = diff(y, t, 2);

    v = [xdot; ydot; 0];
    a = [xddot; yddot; 0];
    F = [0; -m*g; 0];

    % tangential balance: (F - m a) . v = 0 
    % divide out xdot (always a factor) so isolate gives a clean x'' = ...
    eqn = simplify(((F - m*a).' * v) / xdot) == 0;
    xdd = isolate(eqn, xddot);
    xdd = lhs(xdd) == simplify(rhs(xdd));

    % first-order system: Y(1) = x, Y(2) = xdot
    [V, ~] = odeToVectorField(eqn);
    pnames = fieldnames(p)';
    vars   = [{'t', 'Y'}, pnames];

    % beadRHS.m is written for reference only; ode45 uses the in-memory
    % handle, so a half-written / stale file on disk can't break the run
    here = fileparts(mfilename('fullpath'));
    matlabFunction(V, 'Vars', vars, 'File', fullfile(here, 'beadRHS'));
    rhsFun = matlabFunction(V, 'Vars', vars);

    pvals  = struct2cell(p)';
    odefun = @(tt, Y) rhsFun(tt, Y, pvals{:});

    % numeric curve for animation
    X  = sym('X', 'real');
    ps = cellfun(@(n) sym(n, 'real'), pnames, 'UniformOutput', false);
    yN = matlabFunction(curve(X) + 0*X, 'Vars', [{X}, ps]);   % +0*X keeps it vectorized for constants
    yfun = @(xx) yN(xx, pvals{:});
end
