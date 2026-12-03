function dz = triplePendDAErhs(t, z, p)
    % z = [xG1; yG1; th1; xG2; yG2; th2; xG3; yG3; th3; (same 9 rates)]
    % p = struct of parameters
    q  = z(1:9);
    qd = z(10:18);
    th1  = q(3);   th2  = q(6);   th3  = q(9);
    th1d = qd(3);  th2d = qd(6);  th3d = qd(9);

    [A, b] = triplePendDAEAb(th1, th2, th3, th1d, th2d, th3d, ...
                             p.m1, p.m2, p.m3, p.l1, p.l2, p.l3, ...
                             p.d1, p.d2, p.d3, p.I1, p.I2, p.I3, p.g);
    u = A \ b;   % u = [aG1 aG2 aG3 (6), th1dd th2dd th3dd, R_O R_E R_W (6)]

    qdd = [u(1); u(2); u(7); u(3); u(4); u(8); u(5); u(6); u(9)];
    dz = [qd; qdd];
end
