function [output,source] = run_final_extension(source,nTrials,outputParent)
% MATLAB R2024b. [output,source]=run_final_extension; % saved-data analysis
% [output,source]=run_final_extension(source,5); % recover 5 trials per condition
% Source is the full Stage65 ZIP or its extracted result folder.
if nargin<2 || isempty(nTrials), nTrials=0; end
validateattributes(nTrials,{'numeric'},{'scalar','integer','>=',0,'<=',30});
output='';
if nargin<1 || isempty(source)
    [f,p]=uigetfile({'*.zip;*.mat','Stage65 results ZIP or MAT'}, ...
        'Select full Stage65 ZIP (094228_419) or A_Gaussian_46.mat');
    if isequal(f,0), source=''; return; end
    source=fullfile(p,f);
end
source=char(source); cleanup=[]; %#ok<NASGU>
if isfolder(source)
    root=source; outRoot=fileparts(source);
elseif isfile(source)
    [outRoot,~,ext]=fileparts(source);
    if strcmpi(ext,'.zip')
        temp=tempname; mkdir(temp); cleanup=onCleanup(@()rmdir(temp,'s'));
        unzip(source,temp); root=temp;
    elseif strcmpi(ext,'.mat')
        root=outRoot;
    else, error('Select Stage65 ZIP, MAT or folder.'); end
else, error('Source path does not exist.'); end
if nargin>=3 && ~isempty(outputParent), outRoot=char(outputParent); end
if isempty(outRoot), outRoot=pwd; end
F=dir(fullfile(root,'**','A_Gaussian_46.mat'));
assert(numel(F)==1,'Select one full Stage65 run with all 16 representative cases.');
root=F(1).folder;
output=fullfile(outRoot,['final_extension_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]); mkdir(output);
scenarios={'Gaussian_46','Gaussian_181','Gaussian_1km','Gaussian_0p5km','Gaussian_2km','Gaussian_5km','GaussianMixture_95_5','Tracking_outage'};
names=[strcat('A_',scenarios),strcat('B_',scenarios)];
counts=[100 200 400 800 1200 2400 4800];
rows=cell(0,9); events=table(); agents=cell(0,12); accuracy=cell(0,7);
for i=1:numel(names)
    name=names{i}; S=load(fullfile(root,[name '.mat']),'c','nm','ref','data','m','g');
    assert(isfield(S.m,'splitRhat'),'Select improved Stage65 results, not original results.');
    fprintf('Saved representative %s (%d/16)\n',name,i);
    [d1,d2,E,a]=orbit_agent_bus(S.data,S.ref,name,0);
    assert(isequaln(d1,S.data)&&isequaln(d2,S.data),'Message replay mismatch.');
    events=[events;E]; %#ok<AGROW>
    agents(end+1,:)=[{name,0,'Saved replay'},num2cell(a)]; %#ok<AGROW>
    % Cached estimator output only: do not claim fresh algorithm execution.
    accuracy=[accuracy; evalrows(name,0,S.ref,S.m,S.g)]; %#ok<AGROW>
    isSweep=endsWith(name,'Gaussian_46')||endsWith(name,'Gaussian_1km');
    cts=4800; if isSweep, cts=counts; end
    rows=[rows; covariance_rows(S.m,S.g,S.ref,S.data,S.c,cts,name,0,true)]; %#ok<AGROW>
end
A=cell2table(agents,'VariableNames',{'Case','Trial','Mode','Epochs','StateSensorEvents','Scheduled','Available','OutageMissing','SatelliteSent','SensorReceived','MCMCReceived','GSEKFReceived'});
writetable(A,fullfile(output,'agent_summary.csv'));
writetable(events,fullfile(output,'agent_event_log.csv'));
vars={'Case','Trial','Method','RetainedDraws','ScaledNEES','PositionError_m','VelocityError_m_s','MCMCScreenPass','CovarianceValid'};
R=cell2table(rows,'VariableNames',vars); writetable(R,fullfile(output,'representative_consistency.csv'));
write_plots(R,output,'representative');
% Recover the covariance and samples from a small subset of the old paired trials.
% Exact same seed convention as run_stage65_pilot. No parameter tuning.
trialNames={'A_Gaussian_46','A_Gaussian_1km','B_Gaussian_46','B_Gaussian_1km'};
repeatRows=cell(0,9);
for i=1:numel(trialNames)
    name=trialNames{i}; S=load(fullfile(root,[name '.mat']),'c','nm','ref'); c=S.c;
    for j=1:nTrials
        base=10042+9000*startsWith(name,'B_');
        fprintf('Recovered paired trial %s %d/%d\n',name,j,nTrials);
        d=generate_satellite_measurements(c.times,S.ref,S.nm,c,base+j);
        [d1,d2,E,a]=orbit_agent_bus(d,S.ref,name,j);
        assert(isequaln(d1,d2)&&isequaln(d1,d),'Estimator inputs differ.');
        m=run_mcmc_stage65(d1,S.nm,c,base+10000+j);
        g=run_gaussian_sum_ekf(d2,S.nm,c);
        repeatRows=[repeatRows;covariance_rows(m,g,S.ref,d,c,counts,name,j,true)]; %#ok<AGROW>
        accuracy=[accuracy;evalrows(name,j,S.ref,m,g)]; %#ok<AGROW>
        A=[A;cell2table([{name,j,'Recomputed through agents'},num2cell(a)],'VariableNames',A.Properties.VariableNames)]; %#ok<AGROW>
        events=[events;E]; %#ok<AGROW>
        writetable(cell2table(repeatRows,'VariableNames',vars),fullfile(output,'repeat_consistency_trials.csv'));
        % Save compact covariance information; posterior draws can be recovered by seed.
        save(fullfile(output,sprintf('%s_trial%02d_covariance.mat',name,j)), 'm','g','d','c','-v7');
        fprintf('MCMC pass=%d, Rhat=%.5f, split=%.5f, ESS=%.1f\n',m.screenPass,max(m.rhat),max(m.splitRhat),min(m.ess));
    end
end
writetable(A,fullfile(output,'agent_summary.csv'));
writetable(events,fullfile(output,'agent_event_log.csv'));
writetable(cell2table(accuracy,'VariableNames',{'Case','Trial','Method','PositionRMSE_m','VelocityRMSE_m_s','FinalPositionError_m','FinalVelocityError_m_s'}),fullfile(output,'agent_estimation_metrics.csv'));
if nTrials>0
    U=cell2table(repeatRows,'VariableNames',vars);
    write_plots(U,output,'repeated');
end
fprintf('\nOutput: %s\n',output);
if ispc, winopen(output); end
end

function [a,b,E,stats]=orbit_agent_bus(d,truth,name,trial)
% Synchronous message bus; stateful agents receive separate copies of sensor messages.
% Truth is supplied to dynamics and evaluation only; sensor replays existing observations.
n=numel(d.times); assert(size(truth,1)==n && size(truth,2)==6);
empty=d; empty.observations(:)=NaN; empty.available(:)=false; empty.scheduled(:)=false;
empty.noise(:)=NaN; empty.noiseComponent(:)=-1; a=empty; b=empty;
kind=strings(2*n,1); sender=kind; receiver=kind; sensorCount=0; mcCount=0; gsCount=0;
for k=1:n
    stateMsg=struct('kind','SATELLITE_STATE','epoch',k,'time',d.times(k),'state',truth(k,:));
    q=2*k-1; kind(q)="SATELLITE_STATE"; sender(q)="SatelliteDynamicsAgent"; receiver(q)="SensorAgent";
    msg=sensor_receive(stateMsg,d); sensorCount=sensorCount+1;
    kind(q+1)="OBSERVATION"; sender(q+1)="SensorAgent"; receiver(q+1)="MCMC_Agent;GS_EKF_Agent";
    a=estimator_receive(a,msg); mcCount=mcCount+1;
    b=estimator_receive(b,msg); gsCount=gsCount+1;
end
E=table(repmat(string(name),2*n,1),repmat(trial,2*n,1),repelem((1:n)',2),repelem(d.times(:),2),kind,sender,receiver, ...
    'VariableNames',{'Case','Trial','Epoch','Time_s','Event','Sender','Receiver'});
% Event counts exclude end-of-arc estimator/evaluation function calls.
stats=[n,2*n,sum(d.scheduled),sum(d.available),sum(d.scheduled & ~d.available),n,sensorCount,mcCount,gsCount];
end
function msg=sensor_receive(state,d)
k=state.epoch;
msg=struct('epoch',k,'position',d.observations(k,:),'available',d.available(k), ...
    'scheduled',d.scheduled(k),'noise',d.noise(k,:),'component',d.noiseComponent(k));
end
function x=estimator_receive(x,msg)
k=msg.epoch; x.observations(k,:)=msg.position; x.available(k)=msg.available; x.scheduled(k)=msg.scheduled;
x.noise(k,:)=msg.noise; x.noiseComponent(k)=msg.component;
end
function r=evalrows(name,trial,truth,m,g)
a=calculate_orbit_metrics(truth,m.estimatedTrajectory); b=calculate_orbit_metrics(truth,g.estimatedStates);
r={name,trial,'Improved MCMC',1000*a.positionRMSE,1000*a.velocityRMSE,1000*a.finalPositionError,1000*a.finalVelocityError; ...
   name,trial,'GS-EKF',1000*b.positionRMSE,1000*b.velocityRMSE,1000*b.finalPositionError,1000*b.finalVelocityError};
end
function r=covariance_rows(m,g,truth,d,c,counts,name,trial,verify)
% Interleave equal numbers of retained draws per chain. Full covariance at common final epoch.
ch=m.chains(m.burnIn+1:end,:,:); X=reshape(permute(ch,[2 1 3]),[],6);
assert(size(X,1)>=max(counts),'Insufficient retained samples.');
Y=orbit_final_many(X,d.times,c.mu,c.useJ2);
if verify
    old=reshape(ch,[],6); idx=round(linspace(1,size(old,1),min(c.nPaths,size(old,1))));
    chk=orbit_final_many(old(idx,:),d.times,c.mu,c.useJ2);
    assert(max(abs(mean(chk,1)-m.estimatedTrajectory(end,:)))<1e-6,'Vectorized propagation mismatch.');
end
r=cell(0,9); t=truth(end,:);
for k=counts
    [s,ep,ev,ok]=score(mean(Y(1:k,:),1),cov(Y(1:k,:),0),t);
    r(end+1,:)={name,trial,'Improved MCMC',k,s,ep,ev,double(m.screenPass),double(ok)}; %#ok<AGROW>
end
[s,ep,ev,ok]=score(g.estimatedStates(end,:),g.covariances(:,:,end),t);
r(end+1,:)={name,trial,'GS-EKF',0,s,ep,ev,NaN,double(ok)};
end
function [s,ep,ev,ok]=score(mu,P,truth)
e=mu(:)-truth(:); ep=1000*norm(e(1:3)); ev=1000*norm(e(4:6));
P=(P+P')/2; s=NaN; ok=false;
if all(isfinite(P(:)))&&all(isfinite(e))
    [L,flag]=chol(P,'lower');
    if flag==0, q=L\e; s=(q'*q)/6; ok=isfinite(s); end
end
end
function X=orbit_final_many(X,t,mu,j2)
% Same RK4 time grid as satellite_rk4_propagate, vectorized over posterior draws.
last=0;
for k=1:numel(t)
    dt=t(k)-last; n=max(1,ceil(dt/10)); h=dt/n;
    for j=1:n
        a=rhs(X,mu,j2); b=rhs(X+.5*h*a,mu,j2); c=rhs(X+.5*h*b,mu,j2); d=rhs(X+h*c,mu,j2);
        X=X+(h/6)*(a+2*b+2*c+d);
    end
    last=t(k);
end
end
function dx=rhs(X,mu,j2)
r=X(:,1:3); rn=sqrt(sum(r.^2,2)); a=-mu*r./rn.^3;
if j2
    z2=(r(:,3)./rn).^2; b=1.5*1.08262668e-3*mu*6378.137^2./rn.^5;
    a=a+b.*r.*(5*z2-[1 1 3]);
end
dx=[X(:,4:6),a];
end
function write_plots(R,output,prefix)
% Group by case, method, and sample count. Count missing covariance; never silently drop it.
R.PosSquared=R.PositionError_m.^2; R.VelSquared=R.VelocityError_m_s.^2;
[G,C,M,N]=findgroups(string(R.Case),string(R.Method),R.RetainedDraws);
S=table(C,M,N,splitapply(@numel,R.Trial,G),splitapply(@sum,R.CovarianceValid,G), ...
    splitapply(@(x)mean(x,'omitnan'),R.ScaledNEES,G),splitapply(@(x)std(x,'omitnan'),R.ScaledNEES,G), ...
    sqrt(splitapply(@mean,R.PosSquared,G)),sqrt(splitapply(@mean,R.VelSquared,G)), ...
    splitapply(@(x)mean(x,'omitnan'),R.MCMCScreenPass,G), ...
    'VariableNames',{'Case','Method','RetainedDraws','Trials','ValidCovariances','MeanSNEES','StdSNEES','EndpointRMSE_m','EndpointVelocityRMSE_m_s','MCMCPassRate'});
writetable(S,fullfile(output,[prefix '_summary.csv']));
names=["A_Gaussian_46","A_Gaussian_1km","B_Gaussian_46","B_Gaussian_1km"];
for metric=["MeanSNEES","EndpointRMSE_m"]
    f=figure('Color','w','Position',[100 100 1100 760]); tiledlayout(2,2);
    for name=names
        nexttile; a=S(S.Case==name & S.Method=="Improved MCMC",:); a=sortrows(a,'RetainedDraws');
        b=S(S.Case==name & S.Method=="GS-EKF",:);
        semilogx(a.RetainedDraws,a.(char(metric)),'o-','LineWidth',1.5,'DisplayName','Improved MCMC'); hold on;
        yline(b.(char(metric)),':','DisplayName','GS-EKF','LineWidth',1.5);
        if metric=="MeanSNEES", yline(1,'--','DisplayName','Reference 1'); end
        title(strrep(name,'_',' ')); xlabel('Retained draws across four chains');
        if metric=="MeanSNEES", ylabel('Final-state scaled NEES'); else, ylabel('Final-position RMSE (m)'); end
        legend('Location','best'); grid on;
    end
    sgtitle(sprintf('%s: %s (see trial counts in CSV)',prefix,metric),'Interpreter','none');
    path=fullfile(output,[prefix '_' char(metric)]); exportgraphics(f,[path '.png'],'Resolution',180); savefig(f,[path '.fig']);
end
end
