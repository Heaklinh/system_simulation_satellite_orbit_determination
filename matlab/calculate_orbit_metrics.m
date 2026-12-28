function metrics = calculate_orbit_metrics(referenceStates,estimatedStates)
% CALCULATE_ORBIT_METRICS Position/velocity error series, RMSE and endpoint error.
    positionError = vecnorm(estimatedStates(:,1:3)-referenceStates(:,1:3),2,2);
    velocityError = vecnorm(estimatedStates(:,4:6)-referenceStates(:,4:6),2,2);
    metrics.positionError = positionError;
    metrics.velocityError = velocityError;
    metrics.positionRMSE = sqrt(mean(positionError.^2));
    metrics.velocityRMSE = sqrt(mean(velocityError.^2));
    metrics.finalPositionError = positionError(end);
    metrics.finalVelocityError = velocityError(end);
end
