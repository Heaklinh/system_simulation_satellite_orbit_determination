function X = analytical_circular_orbit(times,mu,r0,inclination)
% ANALYTICAL_CIRCULAR_ORBIT Closed-form circular two-body orbit for verification.
% Returns [x y z vx vy vz] with km and km/s.
    times = times(:);
    n = sqrt(mu/r0^3);
    theta = n*times;
    x = r0*cos(theta);
    y = r0*sin(theta)*cos(inclination);
    z = r0*sin(theta)*sin(inclination);
    vx = -r0*n*sin(theta);
    vy = r0*n*cos(theta)*cos(inclination);
    vz = r0*n*cos(theta)*sin(inclination);
    X = [x y z vx vy vz];
end
