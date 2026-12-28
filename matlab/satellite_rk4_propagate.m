function X = satellite_rk4_propagate(x0, times, mu, useJ2, maxStep)
% SATELLITE_RK4_PROPAGATE Fixed-step RK4 propagation at requested epochs.
% times must be increasing and start at zero; units are seconds.
    if nargin < 5, maxStep = 10.0; end
    times = times(:);
    X = zeros(numel(times),6);
    x = x0(:);
    previousTime = 0.0;
    for k = 1:numel(times)
        dt = times(k)-previousTime;
        n = max(1,ceil(dt/maxStep));
        h = dt/n;
        for j = 1:n
            k1 = satellite_orbit_rhs(0,x,mu,useJ2);
            k2 = satellite_orbit_rhs(0,x+0.5*h*k1,mu,useJ2);
            k3 = satellite_orbit_rhs(0,x+0.5*h*k2,mu,useJ2);
            k4 = satellite_orbit_rhs(0,x+h*k3,mu,useJ2);
            x = x+(h/6)*(k1+2*k2+2*k3+k4);
        end
        X(k,:) = x(:).';
        previousTime = times(k);
    end
end
