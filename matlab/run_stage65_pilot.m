function [T,sourceFolder,output] = run_stage65_pilot(sourceFolder,scope,nTrials,outputParent)
% Run on existing observations first. Never overwrites old simulations.
% [T,sourceFolder] = run_stage65_pilot;
% run_stage65_pilot(sourceFolder,'all',0)     % all 16 saved cases
% run_stage65_pilot(sourceFolder,'pilot',3)   % 3 paired repeat trials per 1 km case
% run_stage65_pilot(sourceFolder,'all',30)    % full repeated validation, after pilot
output='';
if nargin<2||isempty(scope), scope='pilot'; end
if nargin<3||isempty(nTrials), nTrials=0; end
scope=validatestring(scope,{'pilot','all'});
validateattributes(nTrials,{'numeric'},{'scalar','integer','nonnegative'});
if nargin<1||isempty(sourceFolder)
    root=fullfile(fileparts(mfilename('fullpath')),'results');
    if ~isfolder(root), root=pwd; end
    [file,folder]=uigetfile(fullfile(root,'*.mat'), ...
        'Select A_Gaussian_1km.mat inside your completed results folder');
    if isequal(file,0), T=table(); sourceFolder=''; return; end
    sourceFolder=folder;
end
sourceFolder=char(sourceFolder);
assert(isfile(fullfile(sourceFolder,'A_Gaussian_1km.mat')) && ...
       isfile(fullfile(sourceFolder,'B_Gaussian_1km.mat')), ...
       'Select the completed BOTH-experiments timestamped results folder.');
assert(exist('satellite_log_posterior','file')==2, ...
       'Copy the patch .m files into the original MATLAB project folder.');
if strcmp(scope,'pilot')
    names={'A_Gaussian_1km','B_Gaussian_1km'};
else
    scenarios={'Gaussian_46','Gaussian_181','Gaussian_1km','Gaussian_0p5km', ...
      'Gaussian_2km','Gaussian_5km','GaussianMixture_95_5','Tracking_outage'};
    names=[strcat('A_',scenarios),strcat('B_',scenarios)];
end
if nargin<4||isempty(outputParent), outputParent=sourceFolder; end
output=fullfile(outputParent,['stage65_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))]);
mkdir(output); rows=cell(0,13);
vars={'Case','Trial','Method','PositionRMSE_km','VelocityRMSE_km_s', ...
    'FinalPositionError_km','FinalVelocityError_km_s','Acceptance_pct', ...
    'MaxRhat','MaxSplitRhat','MinESS','ScreenPass','Runtime_s'};
for i=1:numel(names)
    name=names{i}; path=fullfile(sourceFolder,[name '.mat']);
    assert(isfile(path),'Missing saved case: %s',path);
    S=load(path,'c','nm','data','ref','m','g','tm','tg');
    c=S.c; nm=S.nm; ref=S.ref;
    % Match the original full-run sample budget; do not relax criteria.
    c.mcmcIterations=1500; c.mcmcBurnIn=300; c.mcmcChains=4; c.nPaths=200;
    for trial=0:nTrials
        if trial==0
            data=S.data; g=S.g; tg=S.tg;
            old=S.m; oldMetrics=calculate_orbit_metrics(ref,old.estimatedTrajectory);
            rows(end+1,:)=make_row(name,trial,'Original MCMC',oldMetrics, ...
                100*mean(old.acceptance),max(old.rhat),NaN,min(old.ess),double(old.screenPass),S.tm); %#ok<AGROW>
            mSeed=20261208+i;
        else
            % Same measurement-seed convention as original repeated runner.
            baseSeed=10042+9000*startsWith(name,'B_');
            data=generate_satellite_measurements(c.times,ref,nm,c,baseSeed+trial);
            tic; g=run_gaussian_sum_ekf(data,nm,c); tg=toc;
            mSeed=baseSeed+10000+trial;
        end
        fprintf('\n%s | trial %d of %d\n',name,trial,nTrials);
        tic; m=run_mcmc_stage65(data,nm,c,mSeed); tm=toc;
        mm=calculate_orbit_metrics(ref,m.estimatedTrajectory);
        gm=calculate_orbit_metrics(ref,g.estimatedStates);
        rows(end+1,:)=make_row(name,trial,'Improved MCMC',mm,100*mean(m.acceptance), ...
            max(m.rhat),max(m.splitRhat),min(m.ess),double(m.screenPass),tm); %#ok<AGROW>
        rows(end+1,:)=make_row(name,trial,'GS-EKF',gm,NaN,NaN,NaN,NaN,NaN,tg); %#ok<AGROW>
        T=cell2table(rows,'VariableNames',vars);
        writetable(T,fullfile(output,'stage65_metrics.csv'));
        fprintf('Improved MCMC: Rhat %.5f | split Rhat %.5f | ESS %.0f | acceptance %.2f%% | PASS %d\n', ...
            max(m.rhat),max(m.splitRhat),min(m.ess),100*mean(m.acceptance),m.screenPass);
        if trial==0
            save(fullfile(output,[name '.mat']),'c','nm','data','ref','m','g','mm','gm','tm','tg','old');
            labels={'x_0 (km)','y_0 (km)','z_0 (km)','v_{x0} (km/s)','v_{y0} (km/s)','v_{z0} (km/s)'};
            f=figure('Color','w','Name',[name ' improved chains']); tiledlayout(3,2);
            for j=1:6
                nexttile; plot(squeeze(m.chains(:,:,j))); xline(m.burnIn,'--k'); grid on;
                ylabel(labels{j}); xlabel('Iteration');
                title(sprintf('Rhat %.4f | ESS %.0f',m.rhat(j),m.ess(j)));
            end
            exportgraphics(f,fullfile(output,[name '_chains.png']),'Resolution',180);
            savefig(f,fullfile(output,[name '_chains.fig']));
            f=figure('Color','w','Name',[name ' position error']);
            plot(c.times/60,1000*[oldMetrics.positionError mm.positionError gm.positionError],'LineWidth',1.2);
            grid on; xlabel('Time (min)'); ylabel('Position error (m)');
            legend('Original MCMC','Improved MCMC','GS-EKF','Location','best');
            title(name,'Interpreter','none');
            exportgraphics(f,fullfile(output,[name '_error.png']),'Resolution',180);
            savefig(f,fullfile(output,[name '_error.fig']));
        else
            % Keep diagnostics for each repeated trial.
            diagnostics=struct('rhat',m.rhat,'splitRhat',m.splitRhat,'ess',m.ess, ...
                'acceptance',m.acceptance,'screenPass',m.screenPass,'seed',mSeed);
            save(fullfile(output,sprintf('%s_trial%03d_diagnostics.mat',name,trial)), ...
                'diagnostics','mm','gm');
        end
    end
end
M=T(strcmp(T.Method,'Improved MCMC'),:);
P=groupsummary(M,{'Case'},'mean',{'ScreenPass','Acceptance_pct','PositionRMSE_km','FinalPositionError_km'});
writetable(P,fullfile(output,'stage65_screen_summary.csv'));
if nTrials>0
    U=T(T.Trial>0,:);
    summary=groupsummary(U,{'Case','Method'},{'mean','std'}, ...
        {'PositionRMSE_km','VelocityRMSE_km_s','FinalPositionError_km','Runtime_s'});
    writetable(summary,fullfile(output,'stage65_repeat_summary.csv'));
end
disp(T); fprintf('\nImproved MCMC: %d/%d runs passed (saved + repeated).\n',sum(M.ScreenPass),height(M));
fprintf('Outputs: %s\n',output);
if ispc, winopen(output); end
end
function row=make_row(name,trial,method,m,acc,rhat,sr,ess,pass,runtime)
row={name,trial,method,m.positionRMSE,m.velocityRMSE,m.finalPositionError, ...
    m.finalVelocityError,acc,rhat,sr,ess,pass,runtime};
end
