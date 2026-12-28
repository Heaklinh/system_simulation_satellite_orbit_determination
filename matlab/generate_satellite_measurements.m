function data = generate_satellite_measurements(times, referenceStates, noiseModel, cfg, seed)
% GENERATE_SATELLITE_MEASUREMENTS Noisy Cartesian position observations.
% noiseModel fields: weights, sigmas (km per axis), interval (s), outage (logical).
    if nargin >= 5, rng(seed,'twister'); end
    times = times(:);
    n = numel(times);
    weights = noiseModel.weights(:).';
    weights = weights/sum(weights);
    sigmas = noiseModel.sigmas(:).';
    u = rand(n,1);
    cumulative = cumsum(weights);
    component = ones(n,1);
    for j = 1:numel(weights)-1
        component(u > cumulative(j)) = j+1;
    end
    sigmaByObservation = sigmas(component(:));
    noise = randn(n,3).*sigmaByObservation(:);
    scheduled = abs(mod(times,noiseModel.interval)) < 1e-8;
    available = scheduled;
    if noiseModel.outage
        available(times >= cfg.outageStart & times < cfg.outageEnd) = false;
    end
    observations = referenceStates(:,1:3)+noise;
    observations(~available,:) = NaN;
    noise(~available,:) = NaN;
    component = component - 1; % zero-based labels, matching notebook
    component(~available) = -1;
    data.times = times;
    data.observations = observations;
    data.noise = noise;
    data.available = available;
    data.scheduled = scheduled;
    data.noiseComponent = component;
end
