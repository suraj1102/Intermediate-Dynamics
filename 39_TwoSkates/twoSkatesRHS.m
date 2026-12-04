function dz = twoSkatesRHS(t, z, p)
    % z = [xG; yG; th; xGd; yGd; thd]
    % p = struct of parameters
    th  = z(3);
    qd  = z(4:6);

    [A, b] = twoSkatesAb(th, qd(1), qd(2), qd(3), p.m, p.I, ...
                         p.dAx, p.dAy, p.thetaA, p.dBx, p.dBy, p.thetaB);
    u = A \ b;   % u = [xGdd; yGdd; thdd; NA; NB]

    dz = [qd; u(1:3)];
end
