function test_team_package
% Verify all packaged dependencies and saved representative case fields.
root=fileparts(mfilename('fullpath'));
old=pwd; cleanup=onCleanup(@()cd(old)); %#ok<NASGU>
cd(root); addpath(root,'-begin');
required={'run_satellite_project','test_satellite_project','run_stage65_pilot','run_mcmc_stage65','run_final_extension','satellite_log_posterior','run_gaussian_sum_ekf','satellite_rk4_propagate','satellite_orbit_rhs','generate_satellite_measurements','calculate_orbit_metrics','gaussian_logpdf','reduce_gaussian_mixture','parse_swarm_sp3','itrf_to_arc_local_inertial','analytical_circular_orbit','run_repeated_monte_carlo'};
for i=1:numel(required)
    assert(strcmpi(which(required{i}),fullfile(root,[required{i} '.m'])),'Missing or shadowed function: %s',required{i});
end
assert(numel(dir(fullfile(root,'*.sp3')))==1,'Missing SP3 reference file.');
sc={'Gaussian_46','Gaussian_181','Gaussian_1km','Gaussian_0p5km','Gaussian_2km','Gaussian_5km','GaussianMixture_95_5','Tracking_outage'};
for folder={'01_original','02_improved'}
    for tag={'A','B'}
        for i=1:numel(sc)
            path=fullfile(root,'reference_results',folder{1},[tag{1} '_' sc{i} '.mat']);
            assert(isfile(path),'Missing input: %s',path);
            S=load(path,'c','nm','data','ref','m','g','tm','tg');
            assert(all(isfield(S,{'c','nm','data','ref','m','g','tm','tg'})) && isequal(size(S.ref),[541 6]),'Invalid saved input: %s',path);
            if strcmp(folder{1},'02_improved')
                assert(isfield(S.m,'splitRhat') && isequal(size(S.m.chains),[1500 4 6]),'Invalid saved improved input: %s',path);
            end
        end
    end
end
test_satellite_project;
fprintf('Team package checks passed: all dependencies, SP3, 32 representative MAT files and numerical smoke tests.\n');
end
