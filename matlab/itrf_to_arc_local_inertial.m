function X = itrf_to_arc_local_inertial(T,t)
% ITRF_TO_ARC_LOCAL_INERTIAL Approximate short-arc Earth-fixed to inertial transform.
% This fixed-spin-axis approximation is not a full GCRS/J2000 transformation.
    omega = 7.2921150e-5;
    p = [T.x_itrf_km,T.y_itrf_km,T.z_itrf_km];
    v = [T.vx_itrf_km_s,T.vy_itrf_km_s,T.vz_itrf_km_s];
    X = zeros(numel(t),6);
    for k = 1:numel(t)
        angle = omega*t(k);
        R = [cos(angle),-sin(angle),0;sin(angle),cos(angle),0;0,0,1];
        omegaCrossR = [-omega*p(k,2),omega*p(k,1),0];
        X(k,1:3) = (R*p(k,:).').';
        X(k,4:6) = (R*(v(k,:)+omegaCrossR).').';
    end
end
