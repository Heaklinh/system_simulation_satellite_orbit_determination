function run_calculation_examples
% Reproduce archived quantities without rerunning an estimator. R2024b.
root=fileparts(mfilename('fullpath'));
ref=fullfile(root,'reference_results');
mu=398600.4418; R=6378.137; r=R+500; v=sqrt(mu/r); n=sqrt(mu/r^3);
fprintf('A initial radius %.3f km, speed %.9f km/s, period %.6f min\n',r,v,2*pi/n/60);
S=load(fullfile(ref,'02_improved','A_Gaussian_1km.mat'),'ref','m','g');
e=S.m.estimatedTrajectory-S.ref;
ss=sum(e(:,1:3).^2,'all'); N=size(e,1);
fprintf('Representative A 1km: SSE %.9f km^2 / %d epochs -> RMSE %.6f m\n',ss,N,1000*sqrt(ss/N));
e=S.g.estimatedStates(end,:).'-S.ref(end,:).'; P=S.g.covariances(:,:,end);
L=chol((P+P.')/2,'lower'); z=L\e;
fprintf('Representative A 1km GS-EKF: final scaled NEES = %.9f\n',z.'*z/6);
O=readtable(fullfile(ref,'01_original','All_Monte_Carlo_Trials.csv'),'TextType','string');
T=readtable(fullfile(ref,'02_improved','stage65_metrics.csv'),'TextType','string');
T=T(T.Trial>0,:); M=T(T.Method=="Improved MCMC",:); G=T(T.Method=="GS-EKF",:);
M=sortrows(M,{'Case','Trial'}); G=sortrows(G,{'Case','Trial'});
assert(height(M)==480 && height(G)==480 && isequal(M.Case,G.Case) && isequal(M.Trial,G.Trial),'Unexpected repeated trial keys');
P0=O(O.Method=="MCMC batch",:); pass=M.MaxRhat<=1.01 & M.MaxSplitRhat<=1.01 & M.MinESS>=400;
fprintf('Original passes %d/%d; improved passes %d/%d\n',sum(P0.MCMCScreenPass),height(P0),sum(pass),height(M));
fprintf('Mean RMSE original %.4f m; improved %.4f m; GS-EKF %.4f m\n',1000*mean(P0.PositionRMSE_km),1000*mean(M.PositionRMSE_km),1000*mean(G.PositionRMSE_km));
fprintf('Reduction original to improved %.4f percent\n',100*(1-mean(M.PositionRMSE_km)/mean(P0.PositionRMSE_km)));
fprintf('Mean paired endpoint difference %.6f m; MCMC lower %d of %d\n',1000*mean(M.FinalPositionError_km-G.FinalPositionError_km),sum(M.FinalPositionError_km<G.FinalPositionError_km),height(M));
U=readtable(fullfile(ref,'03_extension','repeated_summary.csv'),'TextType','string');
disp(U(U.RetainedDraws==4800 | U.Method=="GS-EKF",{'Case','Method','Trials','ValidCovariances','MeanSNEES','EndpointRMSE_m'}));
end
