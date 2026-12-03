function dz = doublePendDAErhs(t, z, p)
    % z = [xG1; yG1; th1; xG2; yG2; th2; (same 6 rates)],  p = struct of parameters
    q  = z(1:6);
    qd = z(7:12);
    th1  = q(3);   th2  = q(6);
    th1d = qd(3);  th2d = qd(6);

    [A, b] = doublePendDAEAb(th1, th2, th1d, th2d, ...
                             p.m1, p.m2, p.l1, p.l2, p.d1, p.d2, p.I1, p.I2, p.g);
    u = A \ b;   % u = [aG1x aG1y aG2x aG2y th1dd th2dd ROx ROy REx REy]

    qdd = [u(1); u(2); u(5); u(3); u(4); u(6)];
    dz = [qd; qdd];
end
