function test_satellite_project
% Fast smoke tests; no MCMC required.
mu=398600.4418; R=6378.137; r=R+500; inc=pi/4; v=sqrt(mu/r);
x=[r;0;0;0;v*cos(inc);v*sin(inc)];
t=(0:10:5400).';
a=analytical_circular_orbit(t,mu,r,inc);
b=satellite_rk4_propagate(x,t,mu,false,10);
assert(isequal(size(b),[541 6]));
assert(max(vecnorm(a(:,1:3)-b(:,1:3),2,2))<0.01,'RK4 error exceeds 10 m');
cfg.outageStart=1800; cfg.outageEnd=2400;
nm=struct('weights',[.95 .05],'sigmas',[1 10],'interval',10,'outage',true);
d=generate_satellite_measurements(t,a,nm,cfg,42);
assert(sum(d.available)==481 && sum(d.scheduled)==541);
d2=generate_satellite_measurements(t,a,nm,cfg,42);
assert(isequaln(d.observations,d2.observations));
assert(all(isnan(d.observations(~d.available,:)),'all'));
cfg.mu=mu; cfg.useJ2=false; cfg.priorMean=x; cfg.priorStd=[10;10;10;.02;.02;.02];
cfg.Q=zeros(6); cfg.maxComponents=4; cfg.pruneThreshold=1e-6; cfg.earthRadius=R;
assert(isfinite(satellite_log_posterior(x,d,nm,cfg)));
g=run_gaussian_sum_ekf(d,nm,cfg);
assert(all(isfinite(g.estimatedStates),'all'));
assert(all(abs(sum(g.weightHistory,2)-1)<1e-8));
assert(all(g.componentCount<=cfg.maxComponents));
metric=calculate_orbit_metrics(a,a);
assert(metric.positionRMSE==0);
fprintf('Smoke tests passed: propagation, observations, outage, likelihood, GS-EKF and metrics.\n');
end
