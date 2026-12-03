function dz = doublePendLagrangerhs(t, z, p)
    % z = [th1; th2; th1d; th2d],  p = struct of parameters
    th1  = z(1);  th2  = z(2);
    th1d = z(3);  th2d = z(4);

    [M, b] = doublePendLagrangeMb(th1, th2, th1d, th2d, ...
                                  p.m1, p.m2, p.l1, p.l2, p.d1, p.d2, p.I1, p.I2, p.g);
    qdd = M \ b;

    dz = [th1d; th2d; qdd];
end
