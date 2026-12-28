function dx = satellite_orbit_rhs(~, x, mu, useJ2)
% SATELLITE_ORBIT_RHS Two-body acceleration with optional J2 perturbation.
% State x = [x;y;z;vx;vy;vz], position km, velocity km/s.
    r = x(1:3);
    v = x(4:6);
    rn = norm(r);
    if rn <= 0
        error('Satellite radius must be positive.');
    end
    a = -mu*r/rn^3;
    if useJ2
        J2 = 1.08262668e-3;
        Re = 6378.137; % km
        z2 = (r(3)/rn)^2;
        b = 1.5*J2*mu*Re^2/rn^5;
        a = a + b*[r(1)*(5*z2-1); ...
                   r(2)*(5*z2-1); ...
                   r(3)*(5*z2-3)];
    end
    dx = [v; a];
end
