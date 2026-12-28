function result = run_metropolis_hastings_mcmc(data, noiseModel, cfg, seed)
% RUN_METROPOLIS_HASTINGS_MCMC Batch Bayesian estimation of initial orbit state.
% Uses a Student-t proposal centered at a numerical MAP estimate.
    if nargin >= 4, rng(seed,'twister'); end
    prior = cfg.priorMean(:);
    priorStd = cfg.priorStd(:);
    objective = @(z) -satellite_log_posterior(prior+priorStd.*z,data,noiseModel,cfg);
    options = optimset('Display','off','MaxIter',250,'MaxFunEvals',5000,...
                       'TolX',1e-7,'TolFun',1e-7);
    center = fminsearch(objective,zeros(6,1),options);

    % Finite-difference Hessian in prior-standardized coordinates.
    if ~isfinite(objective(center)), error('MAP initialization failed. Check prior and data.'); end
    H = finite_difference_hessian(objective,center,1e-3);
    H = 0.5*(H+H.')+1e-7*eye(6);
    if any(~isfinite(H(:))), error('Non-finite MAP Hessian.'); end
    [V,D] = eig(H);
    d = max(diag(D),1e-6);
    covariance = V*diag(1./d)*V.';
    covariance = 0.5*(covariance+covariance.');
    L = chol(covariance+1e-12*eye(6),'lower');

    nIter = cfg.mcmcIterations;
    burn = cfg.mcmcBurnIn;
    nChains = cfg.mcmcChains;
    chains = zeros(nIter,nChains,6);
    logTrace = zeros(nIter,nChains);
    acceptance = zeros(nChains,1);
    df = 8;

    for c = 1:nChains
        z = center+2*L*randn(6,1);
        lp = satellite_log_posterior(prior+priorStd.*z,data,noiseModel,cfg);
        if ~isfinite(lp)
            z = center;
            lp = satellite_log_posterior(prior+priorStd.*z,data,noiseModel,cfg);
        end
        accepted = 0;
        for it = 1:nIter
            chi2 = 2*gammaincinv(max(rand,realmin),df/2);
            proposal = center+L*randn(6,1)*sqrt(df/chi2);
            lpNew = satellite_log_posterior(prior+priorStd.*proposal,data,noiseModel,cfg);
            logAlpha = lpNew-lp+student_logq(z,center,L,df)-student_logq(proposal,center,L,df);
            if isfinite(lpNew) && log(rand) < min(0,logAlpha)
                z = proposal;
                lp = lpNew;
                if it > burn, accepted = accepted+1; end
            end
            chains(it,c,:) = (prior+priorStd.*z).';
            logTrace(it,c) = lp;
        end
        acceptance(c) = accepted/(nIter-burn);
    end

    retained = chains(burn+1:end,:,:);
    samples = reshape(retained,[],6);
    posteriorMean = mean(samples,1).';
    posteriorStd = std(samples,0,1).';
    credible = percentile_columns(samples,[2.5 97.5]);

    nPath = min(200,size(samples,1));
    if isfield(cfg,'nPaths'), nPath = min(cfg.nPaths,size(samples,1)); end
    selected = round(linspace(1,size(samples,1),nPath));
    paths = zeros(numel(data.times),6,nPath);
    for j = 1:nPath
        paths(:,:,j) = satellite_rk4_propagate(samples(selected(j),:).',data.times,cfg.mu,cfg.useJ2);
    end
    trajectoryMean = mean(paths,3);
    trajectoryStd = std(paths,0,3);
    trajectoryInterval = zeros(2,numel(data.times),6);
    for k = 1:numel(data.times)
        q = percentile_columns(squeeze(paths(k,:,:)).',[2.5 97.5]);
        trajectoryInterval(:,k,:) = reshape(q,[2 1 6]);
    end

    [rhat,ess] = basic_chain_diagnostics(chains(burn+1:end,:,:));
    result.chains = chains;
    result.logTrace = logTrace;
    result.samples = samples;
    result.posteriorMean = posteriorMean;
    result.posteriorStd = posteriorStd;
    result.credibleIntervals = credible;
    result.acceptance = acceptance;
    result.estimatedTrajectory = trajectoryMean;
    result.trajectoryStd = trajectoryStd;
    result.trajectoryInterval = trajectoryInterval;
    result.rhat = rhat;
    result.ess = ess;
    result.screenPass = all(isfinite(rhat)) && all(rhat <= 1.01) && all(ess >= 400);
    result.burnIn = burn;
end

function q = student_logq(z,center,L,df)
    d = L\(z-center);
    q = -0.5*(df+6)*log1p((d.'*d)/df);
end

function H = finite_difference_hessian(fun,x,h)
    n = numel(x); H = zeros(n);
    f0 = fun(x);
    for i = 1:n
        ei = zeros(n,1); ei(i)=h;
        H(i,i) = (fun(x+ei)-2*f0+fun(x-ei))/h^2;
        for j = i+1:n
            ej = zeros(n,1); ej(j)=h;
            H(i,j) = (fun(x+ei+ej)-fun(x+ei-ej)-fun(x-ei+ej)+fun(x-ei-ej))/(4*h^2);
            H(j,i) = H(i,j);
        end
    end
end

function q = percentile_columns(A,percentages)
    A = sort(A,1);
    n = size(A,1);
    q = zeros(numel(percentages),size(A,2));
    for k = 1:numel(percentages)
        index = 1+(n-1)*percentages(k)/100;
        lo = floor(index); hi = ceil(index);
        q(k,:) = A(lo,:)+(index-lo)*(A(hi,:)-A(lo,:));
    end
end

function [rhat,ess] = basic_chain_diagnostics(chains)
    % Basic multi-chain R-hat and autocorrelation-based ESS screening.
    [n,m,d] = size(chains);
    rhat = zeros(d,1); ess = zeros(d,1);
    for j = 1:d
        x = squeeze(chains(:,:,j));
        chainMean = mean(x,1);
        chainVar = var(x,0,1);
        W = mean(chainVar);
        B = n*var(chainMean,0);
        if ~isfinite(W) || W <= 0
            rhat(j) = Inf; ess(j) = 0; continue;
        end
        varHat = ((n-1)/n)*W+B/n;
        rhat(j) = sqrt(varHat/W);
        rhoSum = 0;
        maxLag = min(200,n-1);
        for lag = 1:2:maxLag
            rhoPair = 0;
            for LAG = lag:min(lag+1,maxLag)
                ac = 0;
                for c = 1:m
                    xc = x(:,c)-mean(x(:,c));
                    ac = ac+sum(xc(1:end-LAG).*xc(1+LAG:end))/max(sum(xc.^2),realmin);
                end
                ac = ac/m;
                rhoPair = rhoPair+ac;
            end
            if rhoPair < 0, break; end
            rhoSum = rhoSum+rhoPair;
        end
        ess(j) = min(m*n,m*n/max(1,1+2*rhoSum));
    end
end
