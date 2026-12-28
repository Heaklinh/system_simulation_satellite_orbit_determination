function [resultsTable, output] = run_satellite_project(mode,experiment,nTrials)
% RUN_SATELLITE_PROJECT MATLAB R2024b edition of the supplied notebook.
% run_satellite_project                    % quick synthetic demonstration
% run_satellite_project('full','A')         % all eight synthetic conditions
% run_satellite_project('full','B')         % all eight Swarm-A conditions
% run_satellite_project('full','both',3)    % both + paired repeat trials
% No additional MATLAB toolboxes are intended to be required.
if nargin<1, mode='quick'; end
if nargin<2, experiment='A'; end
if nargin<3, nTrials=0; end
mode=validatestring(mode,{'quick','full'});
experiment=validatestring(experiment,{'A','B','both'});
validateattributes(nTrials,{'numeric'},{'scalar','integer','nonnegative'});
root=fileparts(mfilename('fullpath'));
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
output=fullfile(root,'results',stamp);
mkdir(output);
cfg.mu=398600.4418; cfg.earthRadius=6378.137;
cfg.useJ2=false; cfg.altitude=500; cfg.inclination=deg2rad(45);
cfg.duration=5400; cfg.dt=10; cfg.times=(0:cfg.dt:cfg.duration).';
cfg.priorStd=[10;10;10;0.02;0.02;0.02];
cfg.priorMean=[6882;-3;2;0.003;5.38;5.39];
cfg.Q=zeros(6); cfg.maxComponents=4; cfg.pruneThreshold=1e-6;
cfg.outageStart=1800; cfg.outageEnd=2400;
cfg.mcmcIterations=1500; cfg.mcmcBurnIn=300; cfg.mcmcChains=4; cfg.nPaths=200;
if strcmp(mode,'quick')
    cfg.mcmcIterations=300; cfg.mcmcBurnIn=60; cfg.nPaths=60;
end
r0=cfg.earthRadius+cfg.altitude; v0=sqrt(cfg.mu/r0);
cfg.trueX0=[r0;0;0;0;v0*cos(cfg.inclination);v0*sin(cfg.inclination)];
names={'Gaussian_46','Gaussian_181','Gaussian_1km','Gaussian_0p5km',...
       'Gaussian_2km','Gaussian_5km','GaussianMixture_95_5','Tracking_outage'};
intervals=[120,30,10,10,10,10,10,10];
weights={[1],[1],[1],[1],[1],[1],[0.95 0.05],[1]};
sigmas={[1],[1],[1],[0.5],[2],[5],[1 10],[1]};
outage=[false,false,false,false,false,false,false,true];
selected=1:8;
if strcmp(mode,'quick'), selected=3; end
if strcmp(experiment,'both'), tags={'A','B'}; else, tags={experiment}; end
rows=cell(0,13);
fprintf('Mode: %s | Output: %s\n',mode,output);
for tagIndex=1:numel(tags)
    tag=tags{tagIndex}; c=cfg;
    if strcmp(tag,'A')
        opts=odeset('RelTol',1e-10,'AbsTol',1e-12);
        [~,ref]=ode45(@(t,x)satellite_orbit_rhs(t,x,c.mu,false),c.times,c.trueX0,opts);
        analytical=analytical_circular_orbit(c.times,c.mu,r0,c.inclination);
        rk4=satellite_rk4_propagate(c.trueX0,c.times,c.mu,false,10);
        rk4fine=satellite_rk4_propagate(c.trueX0,c.times,c.mu,false,5);
        verify=table(c.times,vecnorm(ref(:,1:3)-analytical(:,1:3),2,2)*1000,...
            vecnorm(rk4(:,1:3)-ref(:,1:3),2,2)*1000,...
            vecnorm(rk4fine(:,1:3)-ref(:,1:3),2,2)*1000,...
            'VariableNames',{'Time_s','ODE45_Analytical_m','RK4_10s_m','RK4_5s_m'});
        writetable(verify,fullfile(output,'A_numerical_verification.csv'));
        f=figure('Color','w','Name','A numerical verification');
        semilogy(c.times/60,max(verify{:,2:4},eps),'LineWidth',1.2);
        grid on; xlabel('Time (min)'); ylabel('Position difference (m)');
        legend('ODE45 vs analytical','RK4 10 s vs ODE45','RK4 5 s vs ODE45','Location','best');
        title('Numerical verification'); save_plot(f,output,'A_verification');
    else
        sp3=parse_swarm_sp3(fullfile(root,'SW_OPER_SP3ACOM_2__20250115T235942_20250116T235942_0203.sp3'),'L47');
        assert(height(sp3)>=541,'SP3 contains fewer than 541 valid records.');
        assert(all(seconds(diff(sp3.GPSTime))==10),'Unexpected SP3 cadence.');
        arc=sp3(1:541,:); c.times=seconds(arc.GPSTime-arc.GPSTime(1));
        ref=itrf_to_arc_local_inertial(arc,c.times); c.useJ2=true; c.trueX0=ref(1,:).';
        c.priorMean=[round(ref(1,1:3)/10)*10+[3 -2 4],...
                     round(ref(1,4:6),2)+[0.003 -0.002 0.004]].';
        b0=satellite_rk4_propagate(c.trueX0,c.times,c.mu,false);
        b2=satellite_rk4_propagate(c.trueX0,c.times,c.mu,true);
        mismatch=table(c.times,1000*vecnorm(b0(:,1:3)-ref(:,1:3),2,2),...
            1000*vecnorm(b2(:,1:3)-ref(:,1:3),2,2),...
            'VariableNames',{'Time_s','TwoBodyError_m','J2Error_m'});
        writetable(mismatch,fullfile(output,'B_model_mismatch.csv'));
        f=figure('Color','w','Name','B model mismatch');
        plot(c.times/60,mismatch{:,2:3},'LineWidth',1.2); grid on;
        xlabel('Time (min)'); ylabel('Position error (m)'); title('Swarm-A model discrepancy');
        legend('Two-body','Two-body + J2','Location','best'); save_plot(f,output,'B_model_mismatch');
    end
    writetable(array2table([c.times ref],'VariableNames',...
        {'Time_s','X_km','Y_km','Z_km','VX_km_s','VY_km_s','VZ_km_s'}),...
        fullfile(output,[tag '_reference.csv']));
    for j=selected
        nm=struct('weights',weights{j},'sigmas',sigmas{j},'interval',intervals(j),'outage',outage(j));
        seed=42+9000*strcmp(tag,'B');
        data=generate_satellite_measurements(c.times,ref,nm,c,seed);
        fprintf('%s | %s | observations %d/%d\n',tag,names{j},sum(data.available),sum(data.scheduled));
        tic; m=run_metropolis_hastings_mcmc(data,nm,c,2026+j+seed); tm=toc;
        tic; g=run_gaussian_sum_ekf(data,nm,c); tg=toc;
        mm=calculate_orbit_metrics(ref,m.estimatedTrajectory);
        gm=calculate_orbit_metrics(ref,g.estimatedStates);
        rows(end+1,:)={tag,names{j},'MCMC batch',sum(data.scheduled),sum(data.available),...
            mm.positionRMSE,mm.velocityRMSE,mm.finalPositionError,mm.finalVelocityError,tm,...
            mean(m.acceptance),max(m.rhat),double(m.screenPass)}; %#ok<AGROW>
        rows(end+1,:)={tag,names{j},'GS-EKF filter',sum(data.scheduled),sum(data.available),...
            gm.positionRMSE,gm.velocityRMSE,gm.finalPositionError,gm.finalVelocityError,tg,...
            NaN,NaN,NaN}; %#ok<AGROW>
        prefix=[tag '_' names{j}];
        save(fullfile(output,[prefix '.mat']),'c','nm','data','ref','m','g','mm','gm','tm','tg');
        resultsTable=make_table(rows);
        writetable(resultsTable,fullfile(output,'comparison_metrics.csv'));
        fprintf('  MCMC RMSE %.3f m, GS-EKF RMSE %.3f m, screen=%d\n',...
            1000*mm.positionRMSE,1000*gm.positionRMSE,m.screenPass);
        if j==3 || j==7 || j==8
            plot_case(c,ref,data,m,g,mm,gm,output,prefix);
        end
        if nTrials>0
            trials=run_repeated_monte_carlo(c.times,ref,nm,c,nTrials,10000+seed);
            writetable(trials,fullfile(output,[prefix '_monte_carlo.csv']));
        end
    end
    f=figure('Color','w','Name',[tag ' comparison']);
    ix=strcmp(resultsTable.Experiment,tag);
    a=resultsTable(ix & strcmp(resultsTable.Method,'MCMC batch'),:);
    b=resultsTable(ix & strcmp(resultsTable.Method,'GS-EKF filter'),:);
    tiledlayout(2,1);
    nexttile; bar(1000*[a.PositionRMSE_km b.PositionRMSE_km]); grid on;
    ylabel('Full-arc RMSE (m)'); legend('MCMC batch','GS-EKF');
    xticks(1:height(a)); xticklabels(a.Scenario); xtickangle(20);
    nexttile; bar(1000*[a.FinalPositionError_km b.FinalPositionError_km]); grid on;
    ylabel('Final position error (m)'); xticks(1:height(a));
    xticklabels(a.Scenario); xtickangle(20);
    save_plot(f,output,[tag '_scenario_comparison']);
end
disp(resultsTable);
fprintf('Saved outputs to:\n%s\n',output);
end

function T=make_table(rows)
T=cell2table(rows,'VariableNames',{'Experiment','Scenario','Method','Scheduled','Received',...
    'PositionRMSE_km','VelocityRMSE_km_s','FinalPositionError_km','FinalVelocityError_km_s',...
    'Runtime_s','Acceptance','MaxRhat','MCMCScreenPass'});
end

function plot_case(c,ref,data,m,g,mm,gm,output,prefix)
f=figure('Color','w','Name',[prefix ' orbit']);
[x,y,z]=sphere(40);
surf(c.earthRadius*x,c.earthRadius*y,c.earthRadius*z,'FaceAlpha',.15,...
    'EdgeColor','none','FaceColor',[.3 .5 .8],'HandleVisibility','off'); hold on;
plot3(ref(:,1),ref(:,2),ref(:,3),'k-','LineWidth',1.5);
plot3(data.observations(:,1),data.observations(:,2),data.observations(:,3),'.');
plot3(m.estimatedTrajectory(:,1),m.estimatedTrajectory(:,2),m.estimatedTrajectory(:,3),'--','LineWidth',1.2);
plot3(g.estimatedStates(:,1),g.estimatedStates(:,2),g.estimatedStates(:,3),'-.','LineWidth',1.2);
axis equal; grid on; view(35,25); xlabel('X (km)'); ylabel('Y (km)'); zlabel('Z (km)');
legend('Reference','Observations','MCMC batch','GS-EKF','Location','best');
title(prefix,'Interpreter','none'); save_plot(f,output,[prefix '_orbit']);
f=figure('Color','w','Name',[prefix ' residuals']); tiledlayout(4,1);
for k=1:3
    nexttile; plot(c.times/60,1000*(m.estimatedTrajectory(:,k)-ref(:,k))); hold on;
    plot(c.times/60,1000*(g.estimatedStates(:,k)-ref(:,k))); grid on;
    ylabel(sprintf('%c residual (m)',char('X'+k-1)));
    if k==1, legend('MCMC batch','GS-EKF'); end
end
nexttile; plot(c.times/60,1000*mm.positionError); hold on;
plot(c.times/60,1000*gm.positionError); grid on; ylabel('Norm (m)'); xlabel('Time (min)');
save_plot(f,output,[prefix '_residuals']);
f=figure('Color','w','Name',[prefix ' MCMC diagnostics']); tiledlayout(3,2);
labels={'x_0 (km)','y_0 (km)','z_0 (km)','v_{x0} (km/s)','v_{y0} (km/s)','v_{z0} (km/s)'};
for k=1:6
    nexttile; plot(squeeze(m.chains(:,:,k))); hold on; xline(c.mcmcBurnIn,'--k');
    ylabel(labels{k}); xlabel('Iteration'); grid on;
    title(sprintf('Rhat %.3f | ESS %.0f',m.rhat(k),m.ess(k)));
end
save_plot(f,output,[prefix '_chains']);
f=figure('Color','w','Name',[prefix ' posterior']); tiledlayout(3,2);
for k=1:6
    nexttile; histogram(m.samples(:,k),30); hold on; xline(ref(1,k),'--k','Reference');
    xlabel(labels{k}); ylabel('Count'); grid on;
end
save_plot(f,output,[prefix '_posterior']);
f=figure('Color','w','Name',[prefix ' uncertainty']); tiledlayout(2,1);
nexttile; plot(c.times/60,1000*sqrt(sum(m.trajectoryStd(:,1:3).^2,2))); hold on;
p=squeeze(g.covariances(1,1,:)+g.covariances(2,2,:)+g.covariances(3,3,:));
plot(c.times/60,1000*sqrt(max(p,0))); grid on; ylabel('Position spread (m)');
legend('MCMC posterior (full arc)','GS-EKF sequential');
nexttile; stairs(c.times/60,double(data.available)); ylim([-.1 1.1]);
ylabel('Observation received'); xlabel('Time (min)'); grid on;
save_plot(f,output,[prefix '_uncertainty']);
end

function save_plot(f,folder,name)
exportgraphics(f,fullfile(folder,[name '.png']),'Resolution',180);
savefig(f,fullfile(folder,[name '.fig']));
end
