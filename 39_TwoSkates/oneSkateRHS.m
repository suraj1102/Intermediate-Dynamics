function dz = oneSkateRHS(t, z, p)
    % z = [xG; yG; th; xGd; yGd; thd]
    % p = struct of parameters
    th  = z(3);
    qd  = z(4:6);

    [A, b] = oneSkateAb(th, qd(1), qd(2), qd(3), p.m, p.I, p.dSx, p.dSy, p.thetaS);
    u = A \ b;   % u = [xGdd; yGdd; thdd; N]

    dz = [qd; u(1:3)];
end
