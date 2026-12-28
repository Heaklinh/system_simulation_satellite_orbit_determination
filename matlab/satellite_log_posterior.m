function lp = satellite_log_posterior(theta, data, noiseModel, cfg)
% SATELLITE_LOG_POSTERIOR Log posterior for the unknown initial six-state vector.
    theta = theta(:);
    if any(~isfinite(theta)) || norm(theta(1:3)) <= cfg.earthRadius
        lp = -Inf;
        return;
    end
    z = (theta-cfg.priorMean)./cfg.priorStd;
    use = data.available;
    if ~any(use), lp = -Inf; return; end
    predicted = satellite_rk4_propagate(theta,data.times(use),cfg.mu,cfg.useJ2);
    residual = data.observations(use,:)-predicted(:,1:3);
    ss = sum(residual.^2,2);
    w = noiseModel.weights(:).'; w = w/sum(w);
    s = noiseModel.sigmas(:).';
    terms = zeros(numel(ss),numel(w));
    for j = 1:numel(w)
        terms(:,j) = log(w(j))-3*log(s(j))-1.5*log(2*pi)-ss/(2*s(j)^2);
    end
    lp = -0.5*(z.'*z)+sum(local_logsumexp(terms,2));
end

function y = local_logsumexp(A,dim)
    if nargin < 2, dim = 1; end
    m = max(A,[],dim);
    y = m+log(sum(exp(A-m),dim));
end
