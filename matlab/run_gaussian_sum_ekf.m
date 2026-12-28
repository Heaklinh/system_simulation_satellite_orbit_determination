function result = run_gaussian_sum_ekf(data, noiseModel, cfg)
% RUN_GAUSSIAN_SUM_EKF Gaussian-sum extended Kalman filter.
% The measurement observes position only: H = [I3 0].
    H = [eye(3),zeros(3)];
    weights = noiseModel.weights(:).';
    weights = weights/sum(weights);
    sigmas = noiseModel.sigmas(:).';

    components = struct('mean',cfg.priorMean(:),...
                        'cov',diag(cfg.priorStd(:).^2),'weight',1.0);
    n = numel(data.times);
    estimates = zeros(n,6);
    covariances = zeros(6,6,n);
    componentCount = zeros(n,1);
    weightHistory = zeros(n,cfg.maxComponents);

    for k = 1:n
        % Prediction: all Gaussian components follow the orbital dynamics.
        if k > 1
            dt = data.times(k)-data.times(k-1);
            for j = 1:numel(components)
                [xp,Phi] = transition_with_jacobian(components(j).mean,dt,cfg);
                Pp = Phi*components(j).cov*Phi.'+cfg.Q;
                components(j).mean = xp;
                components(j).cov = 0.5*(Pp+Pp.');
            end
        end

        % Measurement update is skipped when tracking is unavailable.
        if data.available(k)
            branches = struct('mean',{},'cov',{},'weight',{});
            logWeights = [];
            y = data.observations(k,:).';
            for j = 1:numel(components)
                mPred = components(j).mean;
                PPred = components(j).cov;
                innovation = y-H*mPred;
                for q = 1:numel(weights)
                    R = sigmas(q)^2*eye(3);
                    S = H*PPred*H.'+R;
                    S = 0.5*(S+S.')+1e-12*eye(3);
                    K = (S\(H*PPred)).';
                    mUp = mPred+K*innovation;
                    I_KH = eye(6)-K*H;
                    PUp = I_KH*PPred*I_KH.'+K*R*K.';
                    PUp = 0.5*(PUp+PUp.');
                    branches(end+1) = struct('mean',mUp,'cov',PUp,'weight',1.0); %#ok<AGROW>
                    logWeights(end+1,1) = log(max(components(j).weight,1e-300)) ...
                        +log(max(weights(q),1e-300)) ...
                        +gaussian_logpdf(innovation,zeros(3,1),S); %#ok<AGROW>
                end
            end
            logWeights = logWeights-max(logWeights);
            branchWeights = exp(logWeights)/sum(exp(logWeights));
            for j = 1:numel(branches), branches(j).weight = branchWeights(j); end
            components = reduce_gaussian_mixture(branches,cfg.maxComponents,cfg.pruneThreshold);
        end

        % Moment-match the retained mixture to one mean and covariance.
        meanMix = zeros(6,1);
        for j = 1:numel(components)
            meanMix = meanMix+components(j).weight*components(j).mean;
        end
        covMix = zeros(6);
        for j = 1:numel(components)
            d = components(j).mean-meanMix;
            covMix = covMix+components(j).weight*(components(j).cov+d*d.');
        end
        estimates(k,:) = meanMix.';
        covariances(:,:,k) = 0.5*(covMix+covMix.');
        componentCount(k) = numel(components);
        [~,order] = sort([components.weight],'descend');
        for j = 1:min(cfg.maxComponents,numel(order))
            weightHistory(k,j) = components(order(j)).weight;
        end
    end
    result.estimatedStates = estimates;
    result.covariances = covariances;
    result.componentCount = componentCount;
    result.weightHistory = weightHistory;
end

function [xp,Phi] = transition_with_jacobian(x,dt,cfg)
    xp = satellite_rk4_propagate(x,dt,cfg.mu,cfg.useJ2).';
    steps = [1e-3;1e-3;1e-3;1e-6;1e-6;1e-6];
    Phi = zeros(6);
    for j = 1:6
        e = zeros(6,1); e(j)=steps(j);
        plus = satellite_rk4_propagate(x+e,dt,cfg.mu,cfg.useJ2).';
        minus = satellite_rk4_propagate(x-e,dt,cfg.mu,cfg.useJ2).';
        Phi(:,j) = (plus-minus)/(2*steps(j));
    end
end
