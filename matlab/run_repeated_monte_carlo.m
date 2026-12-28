function trials = run_repeated_monte_carlo(times,referenceStates,noiseModel,cfg,nTrials,baseSeed)
% RUN_REPEATED_MONTE_CARLO Paired repeated trials for MCMC and GS-EKF.
% Both methods receive the same generated observations in each trial.
    if nargin < 6, baseSeed = 10000; end
    rows = cell(2*nTrials,7);
    row = 0;
    for trial = 1:nTrials
        data = generate_satellite_measurements(times,referenceStates,noiseModel,cfg,baseSeed+trial);
        m = run_metropolis_hastings_mcmc(data,noiseModel,cfg,baseSeed+10000+trial);
        g = run_gaussian_sum_ekf(data,noiseModel,cfg);
        mm = calculate_orbit_metrics(referenceStates,m.estimatedTrajectory);
        gm = calculate_orbit_metrics(referenceStates,g.estimatedStates);
        row = row+1;
        rows(row,:) = {trial,'MCMC batch',mm.positionRMSE,mm.finalPositionError,...
            mm.velocityRMSE,mm.finalVelocityError,m.screenPass};
        row = row+1;
        rows(row,:) = {trial,'GS-EKF filter',gm.positionRMSE,gm.finalPositionError,...
            gm.velocityRMSE,gm.finalVelocityError,NaN};
    end
    trials = cell2table(rows,'VariableNames',{'Trial','Method','PositionRMSE_km',...
        'FinalPositionError_km','VelocityRMSE_km_s','FinalVelocityError_km_s','MCMCScreenPass'});
end
