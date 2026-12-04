function dz = triplePendLagrangerhs(t, z, p)
    % z = [th1; th2; th3; th1d; th2d; th3d],  p = struct of parameters
    th1  = z(1);  th2  = z(2);  th3  = z(3);
    th1d = z(4);  th2d = z(5);  th3d = z(6);

    [M, b] = triplePendLagrangeMb(th1, th2, th3, th1d, th2d, th3d, ...
                                  p.m1, p.m2, p.m3, p.l1, p.l2, p.l3, ...
                                  p.d1, p.d2, p.d3, p.I1, p.I2, p.I3, p.g);
    qdd = M \ b;

    dz = [th1d; th2d; th3d; qdd];
end
