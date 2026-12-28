"""Recalculate team statistics from archived CSV/MAT; never modifies original files."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.io import loadmat
ROOT=Path(__file__).resolve().parents[1]
REF=ROOT/'matlab'/'reference_results'; OUT=Path(__file__).parent/'verified'; OUT.mkdir(exist_ok=True)
orig=pd.read_csv(REF/'01_original'/'All_Monte_Carlo_Trials.csv')
new=pd.read_csv(REF/'02_improved'/'stage65_metrics.csv'); new=new[new.Trial>0].copy()
metrics=['PositionRMSE_km','VelocityRMSE_km_s','FinalPositionError_km']
assert len(orig)==960 and len(new)==960
assert not new.duplicated(['Case','Trial','Method']).any()
m=new[new.Method=='Improved MCMC']; g=new[new.Method=='GS-EKF']; assert len(m)==len(g)==480
passed=(m.MaxRhat<=1.01)&(m.MaxSplitRhat<=1.01)&(m.MinESS>=400)
assert (passed.astype(int)==m.ScreenPass).all()
print('Original screening:',int(orig.loc[orig.Method=='MCMC batch','MCMCScreenPass'].sum()),'/480')
print('Improved screening:',int(passed.sum()),'/480; worst Rhat/split, min ESS:',m.MaxRhat.max(),m.MaxSplitRhat.max(),m.MinESS.min())
print('Original means (km, km/s):\n',orig.groupby('Method')[metrics].mean())
print('Improved stage means (km, km/s, s):\n',new.groupby('Method')[metrics+['Runtime_s']].mean())
new.groupby(['Case','Method'])[metrics+['Runtime_s']].agg(['count','mean','std']).to_csv(OUT/'scenario_summary.csv')
# Pair by exact scenario and trial, resample within each scenario. Do not pool Python.
p=m.merge(g,on=['Case','Trial'],suffixes=('_m','_g'),validate='one_to_one'); assert len(p)==480
rng=np.random.default_rng(20261211); rows=[]
for k in metrics+['Runtime_s']:
 d=p[k+'_m']-p[k+'_g']; sim=np.zeros(10000)
 for _,idx in p.groupby('Case').groups.items():
  v=d.loc[idx].to_numpy(); sim+=v[rng.integers(0,len(v),(len(sim),len(v)))].mean(1)*len(v)/len(p)
 lo,hi=np.quantile(sim,[.025,.975]); rows.append([k,len(d),d.mean(),lo,hi,int((d<0).sum())])
pd.DataFrame(rows,columns=['Metric','Pairs','MeanDifference','CI_low','CI_high','MCMC_lower']).to_csv(OUT/'paired_bootstrap.csv',index=False)
# Independently recompute saved trajectory errors.
rows=[]
for f in sorted((REF/'02_improved').glob('*.mat')):
 s=loadmat(f,simplify_cells=True)
 for method,est,stored in [('Improved MCMC',s['m']['estimatedTrajectory'],s['mm']),('GS-EKF',s['g']['estimatedStates'],s['gm'])]:
  e=est-s['ref']; pos=np.linalg.norm(e[:,:3],axis=1); vel=np.linalg.norm(e[:,3:],axis=1)
  rmse=np.sqrt(np.mean(pos**2)); vrmse=np.sqrt(np.mean(vel**2)); assert np.allclose([rmse,vrmse,pos[-1]],[stored['positionRMSE'],stored['velocityRMSE'],stored['finalPositionError']],rtol=1e-10,atol=1e-12)
  rows.append([f.stem,method,1000*rmse,1000*vrmse,1000*pos[-1]])
assert len(rows)==32
pd.DataFrame(rows,columns=['Case','Method','PositionRMSE_m','VelocityRMSE_m_s','FinalPositionError_m']).to_csv(OUT/'recomputed_representatives.csv',index=False)
# Check actual full covariance GS-EKF SNEES for 20 reruns.
q=pd.read_csv(REF/'03_extension'/'repeat_consistency_trials.csv'); assert len(q)==160 and q.CovarianceValid.eq(1).all()
check=[]
for f in sorted((ROOT/'archive').glob('*_covariance.mat')):
 case,trial=f.stem.replace('_covariance','').rsplit('_trial',1); trial=int(trial)
 s=loadmat(f,simplify_cells=True); truth=loadmat(REF/'02_improved'/f'{case}.mat',simplify_cells=True)['ref'][-1]; e=s['g']['estimatedStates'][-1]-truth; P=s['g']['covariances'][:,:,-1]; L=np.linalg.cholesky((P+P.T)/2); w=np.linalg.solve(L,e); snees=w@w/6
 target=q[(q.Case==case)&(q.Trial==trial)&(q.Method=='GS-EKF')].ScaledNEES.item(); assert np.isclose(snees,target,rtol=1e-8,atol=1e-10); check.append([case,trial,snees,target])
assert len(check)==20
pd.DataFrame(check,columns=['Case','Trial','Recomputed_GS_SNEES','Archived']).to_csv(OUT/'covariance_check.csv',index=False)
q.groupby(['Case','Method','RetainedDraws']).ScaledNEES.agg(['count','mean','std']).to_csv(OUT/'snees_summary.csv')
a=pd.read_csv(REF/'03_extension'/'agent_summary.csv'); print('Agent state/sensor events:',int(a.StateSensorEvents.sum())); print('Verified trajectory rows:',len(rows),'GS covariance rows:',len(check)); print('Saved outputs:',OUT)
# Optional independently propagate all retained draws to check 140 MCMC covariance scores.
import sys
if '--posterior' in sys.argv:
 def rhs(X,mu,j2):
  r=X[:,:3]; rn=np.linalg.norm(r,axis=1); a=-mu*r/rn[:,None]**3
  if j2:
   z2=(r[:,2]/rn)**2; b=1.5*1.08262668e-3*mu*6378.137**2/rn**5
   a+=b[:,None]*r*(5*z2[:,None]-np.array([1,1,3]))
  return np.column_stack((X[:,3:],a))
 def propagate_end(X,t,mu,j2):
  X=X.copy(); last=0.
  for tk in t:
   dt=tk-last; n=max(1,int(np.ceil(dt/10))); h=dt/n
   if h!=0:
    for _ in range(n):
     a=rhs(X,mu,j2); b=rhs(X+.5*h*a,mu,j2); c=rhs(X+.5*h*b,mu,j2); d=rhs(X+h*c,mu,j2)
     X+=h/6*(a+2*b+2*c+d)
   last=tk
  return X
 scores=[]
 for f in sorted((ROOT/'archive').glob('*_covariance.mat')):
  case,trial=f.stem.replace('_covariance','').rsplit('_trial',1); trial=int(trial)
  s=loadmat(f,simplify_cells=True); truth=loadmat(REF/'02_improved'/f'{case}.mat',simplify_cells=True)['ref'][-1]; cfg=s['c']; m=s['m']
  X=m['chains'][int(m['burnIn']):].reshape(-1,6)
  Y=propagate_end(X,s['d']['times'],cfg['mu'],cfg['useJ2'])
  for n in [100,200,400,800,1200,2400,4800]:
   Z=Y[:n]; e=Z.mean(axis=0)-truth; P=np.cov(Z,rowvar=False); L=np.linalg.cholesky(P); w=np.linalg.solve(L,e); snees=w@w/6
   target=q[(q.Case==case)&(q.Trial==trial)&(q.Method=='Improved MCMC')&(q.RetainedDraws==n)].ScaledNEES.item()
   assert np.isclose(snees,target,rtol=1e-6,atol=1e-8),(case,trial,n,snees,target)
   scores.append([case,trial,n,snees,target])
  print('Posterior checked:',case,trial,flush=True)
 assert len(scores)==140
 pd.DataFrame(scores,columns=['Case','Trial','RetainedDraws','Recomputed_MCMC_SNEES','Archived']).to_csv(OUT/'posterior_covariance_check.csv',index=False)
 print('All 140 MCMC covariance scores verified.')
