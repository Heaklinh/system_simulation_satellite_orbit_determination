function R = run_orbit_team(mode,nTrials,nCov)
% RUN_ORBIT_TEAM Unified MATLAB R2024b launcher for the three project stages.
% Run from this folder. No input files outside this package are required.
%   R=run_orbit_team('demo');            % 2 saved cases, improved sampler
%   R=run_orbit_team('representative');  % all 16 cases, fresh, no repeat trials
%   R=run_orbit_team('full',30,5);        % full fresh reproduction, expensive
%   R=run_orbit_team('original',30);      % original stage only, fresh
%   R=run_orbit_team('improve',30);       % improved stage only, archived inputs
%   R=run_orbit_team('extension',5);      % ABS/SNEES, archived improved inputs
%   R=run_orbit_team('review');           % inspect existing results, no simulation
if nargin<1 || isempty(mode), mode='demo'; end
mode=validatestring(mode,{'demo','representative','full','original','improve','extension','review'});
if nargin<2 || isempty(nTrials)
    if strcmp(mode,'full'), nTrials=30;
    elseif strcmp(mode,'extension'), nTrials=5;
    else, nTrials=0; end
end
if nargin<3 || isempty(nCov), nCov=min(5,nTrials); end
validateattributes(nTrials,{'numeric'},{'scalar','integer','>=',0,'<=',30});
validateattributes(nCov,{'numeric'},{'scalar','integer','>=',0,'<=',30});
root=fileparts(mfilename('fullpath'));
% Run in package folder so older copies on the MATLAB path do not shadow helpers.
oldFolder=pwd; restoreFolder=onCleanup(@()cd(oldFolder)); %#ok<NASGU>
cd(root); addpath(root,'-begin');
ref=fullfile(root,'reference_results');
original=fullfile(ref,'01_original'); improved=fullfile(ref,'02_improved');
R=struct('mode',mode,'original','','improved','','extension','','archive',ref);
fprintf('\nSatellite Orbit Team | %s\n',upper(mode));
if strcmp(mode,'review')
    R.original=original; R.improved=improved; R.extension=fullfile(ref,'03_extension');
    T=readtable(fullfile(improved,'stage65_metrics.csv'),'TextType','string');
    M=T(T.Trial>0 & T.Method=="Improved MCMC",:);
    fprintf('Archived improved MCMC repeated screening: %d/%d\n',sum(M.ScreenPass==1),height(M));
    disp(readtable(fullfile(R.extension,'repeated_summary.csv')));
    fprintf('Archived results (not newly computed):\n%s\n',ref);
    if ispc, winopen(ref); end
    return;
end
if strcmp(mode,'full')
    assert(nCov<=nTrials,'Covariance subset cannot exceed the full repeated trial count.');
end
out=fullfile(root,'results'); if ~isfolder(out), mkdir(out); end
switch mode
    case 'demo'
        assert(nTrials==0,'Demo uses two representative cases only. Use improve for repeats.');
        R.original=original;
        [~,~,R.improved]=run_stage65_pilot(original,'pilot',0,out);
    case 'original'
        [~,R.original]=run_satellite_project('full','both',nTrials);
    case 'improve'
        R.original=original;
        [~,~,R.improved]=run_stage65_pilot(original,'all',nTrials,out);
    case 'extension'
        R.improved=improved;
        [R.extension,~]=run_final_extension(improved,nTrials,out);
    case {'representative','full'}
        if strcmp(mode,'representative'), nTrials=0; nCov=0; end
        test_satellite_project;
        fprintf('\n=== 1/3: Original MCMC and GS-EKF ===\n');
        [~,R.original]=run_satellite_project('full','both',nTrials);
        fprintf('\n=== 2/3: Improved MCMC ===\n');
        [T,~,R.improved]=run_stage65_pilot(R.original,'all',nTrials,out);
        M=T(strcmp(T.Method,'Improved MCMC'),:);
        if any(M.ScreenPass~=1)
            warning('One or more MCMC screens did not pass. Keep and report failures; inspect diagnostics.');
        end
        fprintf('\n=== 3/3: Agent replay and covariance / sample-size study ===\n');
        [R.extension,~]=run_final_extension(R.improved,nCov,out);
end
fprintf('\nCompleted requested mode: %s\n',mode);
disp(R);
% Archive remains unchanged; record actual locations for handoff and reruns.
stamp=char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
save(fullfile(out,['team_run_' stamp '.mat']),'R');
if ispc, winopen(out); end
end
