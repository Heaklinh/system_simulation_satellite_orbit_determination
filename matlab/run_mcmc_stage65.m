function result = run_mcmc_stage65(data, noiseModel, cfg, seed)
% R2024b: same nonlinear posterior, improved MAP and fixed hybrid MH kernels.
% Does not use reference truth. No adaptation during retained sampling.
if nargin>=4, rng(seed,'twister'); end
prior=cfg.priorMean(:); priorStd=cfg.priorStd(:);
assert(numel(prior)==6 && all(priorStd>0),'Invalid prior.');
use=logical(data.available(:)); assert(any(use),'No observations.');
times=data.times(use); y=data.observations(use,:);
w=noiseModel.weights(:).'; w=w/sum(w); s=noiseModel.sigmas(:).';
assert(all(w>0)&&all(s>0)&&numel(w)==numel(s),'Invalid noise model.');
logTarget=@(z) satellite_log_posterior(prior+priorStd.*z,data,noiseModel,cfg);
center=zeros(6,1); mapLP=logTarget(center);
assert(isfinite(mapLP),'Nonfinite initial posterior.');
% Iteratively reweighted Gauss-Newton in prior-standardized coordinates.
% Exact log posterior used for line search and every MH accept/reject.
for mapIter=1:30
    [A,b]=local_system(center,prior,priorStd,times,y,w,s,cfg);
    step=A\b;
    if norm(step)<1e-7, break; end
    improved=false;
    for k=0:19
        candidate=center+2^(-k)*step;
        trialLP=logTarget(candidate);
        if isfinite(trialLP)&&trialLP>mapLP
            center=candidate; mapLP=trialLP; improved=true; break;
        end
    end
    if ~improved, break; end
end
[A,b]=local_system(center,prior,priorStd,times,y,w,s,cfg);
[~,R]=qr(A,0);
L=R\eye(6); % local covariance = inv(R)*inv(R)'; no Hessian clipping
assert(all(isfinite(L(:))),'Invalid proposal factor.');
nIter=cfg.mcmcIterations; burn=cfg.mcmcBurnIn; nChains=cfg.mcmcChains;
assert(nChains>=2 && burn>=0 && nIter-burn>=8,'Invalid chain lengths.');
chains=zeros(nIter,nChains,6); logTrace=zeros(nIter,nChains);
acceptance=zeros(nChains,1); df=12;
for c=1:nChains
    z=center+2*L*randn(6,1); lp=logTarget(z);
    if ~isfinite(lp), z=center; lp=mapLP; end
    accepted=0;
    for it=1:nIter
        % Random mixture of two individually reversible MH kernels.
        % 80% Student-t independence; 20% symmetric Gaussian random walk.
        if rand<0.8
            chi2=2*gammaincinv(max(rand,realmin),df/2);
            proposal=center+L*randn(6,1)*sqrt(df/chi2);
            qratio=student_q(z,center,R,df)-student_q(proposal,center,R,df);
        else
            proposal=z+(2.38/sqrt(6))*L*randn(6,1);
            qratio=0;
        end
        lpNew=logTarget(proposal);
        logAlpha=lpNew-lp+qratio;
        if isfinite(lpNew)&&log(rand)<min(0,logAlpha)
            z=proposal; lp=lpNew;
            if it>burn, accepted=accepted+1; end
        end
        chains(it,c,:)=(prior+priorStd.*z).';
        logTrace(it,c)=lp;
    end
    acceptance(c)=accepted/(nIter-burn);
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
        q = percentile_columns(reshape(paths(k,:,:),6,nPath).',[2.5 97.5]);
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
    nHalf=floor(size(retained,1)/2);
    split=cat(2,retained(1:nHalf,:,:),retained(end-nHalf+1:end,:,:));
    [result.splitRhat,~]=basic_chain_diagnostics(split);
    result.originalScreenPass=result.screenPass;
    result.screenPass=result.screenPass && all(isfinite(result.splitRhat)) && all(result.splitRhat<=1.01);
    result.burnIn = burn;
    result.mapState=prior+priorStd.*center;
    result.mapLogPosterior=mapLP;
    result.mapIterations=mapIter;
    result.mapStepNorm=norm(A\b);
    result.proposalFactor=L;
    result.sampler='Gauss-Newton preconditioned hybrid MH';
end

function [A,b]=local_system(z,prior,priorStd,times,y,w,s,cfg)
    pred=positions(z,prior,priorStd,times,cfg); r=y-pred;
    terms=log(w)-3*log(s)-sum(r.^2,2)./(2*s.^2);
    mx=max(terms,[],2); probs=exp(terms-mx); probs=probs./sum(probs,2);
    weight=sqrt(probs*(1./s(:).^2));
    J=zeros(numel(y),6); h=1e-4;
    for j=1:6
        d=zeros(6,1); d(j)=h;
        diff=(positions(z+d,prior,priorStd,times,cfg)-positions(z-d,prior,priorStd,times,cfg))/(2*h);
        J(:,j)=reshape((diff.*weight).',[],1);
    end
    A=[J;eye(6)]; b=[reshape((r.*weight).',[],1);-z];
end
function p=positions(z,prior,priorStd,times,cfg)
    X=satellite_rk4_propagate(prior+priorStd.*z,times,cfg.mu,cfg.useJ2);
    p=X(:,1:3);
end
function q=student_q(z,center,R,df)
    u=R*(z-center); q=-0.5*(df+6)*log1p((u.'*u)/df);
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
