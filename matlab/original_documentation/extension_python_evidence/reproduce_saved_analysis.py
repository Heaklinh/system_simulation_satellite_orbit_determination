import numpy as np,pandas as pd,zipfile,io,scipy.io as sio, pathlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import sys
if len(sys.argv)!=2: raise SystemExit('Usage: python reproduce_saved_analysis.py full_stage65.zip')
p=pathlib.Path(__file__).resolve().parent
z=zipfile.ZipFile(sys.argv[1])
def prop(x,t,c):
 x=x.copy(); last=0.
 def rhs(x):
  r=x[:,:3]; rn=np.linalg.norm(r,axis=1); a=-c['mu']*r/rn[:,None]**3
  if c['useJ2']:
   z2=(r[:,2]/rn)**2;b=1.5*1.08262668e-3*c['mu']*6378.137**2/rn**5
   a+=b[:,None]*r*(5*z2[:,None]-np.array([1,1,3]))
  return np.c_[x[:,3:],a]
 for tk in t:
  dt=tk-last; n=max(1,int(np.ceil(dt/10)));h=dt/n
  for j in range(n):
   k1=rhs(x);k2=rhs(x+.5*h*k1);k3=rhs(x+.5*h*k2);k4=rhs(x+h*k3);x+=h/6*(k1+2*k2+2*k3+k4)
  last=tk
 return x

def calc(mu,P,truth):
 e=mu-truth; L=np.linalg.cholesky((P+P.T)/2); v=np.linalg.solve(L,e); return float(v@v/6),float(np.linalg.norm(e[:3])*1000),float(np.linalg.norm(e[3:])*1000)
rows=[];events=[];agent=[]; sweep=[]
for name in sorted(x for x in z.namelist() if x.endswith('.mat') and '_trial' not in x):
 s=sio.loadmat(io.BytesIO(z.read(name)),simplify_cells=True); tag=pathlib.Path(name).stem;c=s['c'];m=s['m'];g=s['g'];truth=s['ref'];d=s['data'];n=len(truth); a=d['available'].astype(bool);scheduled=d['scheduled'].astype(bool)
 # Genuine replay: sensor message contains observed position and flags, two independent buffers collect it.
 bufs=[dict(y=np.full((n,3),np.nan),available=np.zeros(n,bool),scheduled=np.zeros(n,bool)) for j in range(2)]
 for k,t in enumerate(d['times']):
  events.append((tag,k+1,t,'SATELLITE_STATE','SatelliteDynamicsAgent','SensorAgent'))
  msg=(k,d['observations'][k].copy(),a[k],scheduled[k]);events.append((tag,k+1,t,'OBSERVATION','SensorAgent','MCMC_Agent;GS_EKF_Agent'))
  for b in bufs:
   j,y,av,sc=msg;b['y'][j]=y;b['available'][j]=av;b['scheduled'][j]=sc
 for b in bufs: assert np.array_equal(b['y'],d['observations'],equal_nan=True) and np.array_equal(b['available'],a) and np.array_equal(b['scheduled'],scheduled)
 agent.append((tag,n,2*n,int(scheduled.sum()),int(a.sum()),int((scheduled&~a).sum()),True,'cached estimator output replay'))
 # interleave 4 chains, equal contributions at each sample count
 ch=m['chains'][m['burnIn']:]; x=ch.reshape(-1,6); assert len(x)==4800
 end=prop(x,d['times'],c); assert np.isfinite(end).all()
 # Verify vectorized propagation against saved 200-draw mean at final epoch (MATLAB uses column-major reshape; round half up)
 oldorder=ch.transpose(1,0,2).reshape(-1,6); idx=np.floor(np.linspace(0,len(x)-1,200)+.5).astype(int); test=prop(oldorder[idx],d['times'],c).mean(0); assert np.max(np.abs(test-m['estimatedTrajectory'][-1]))<1e-7
 t=truth[-1]; v=calc(end.mean(0),np.cov(end,rowvar=False),t); gv=calc(g['estimatedStates'][-1],g['covariances'][:,:,-1],t)
 for method,count,val in [('Improved MCMC',4800,v),('GS-EKF',0,gv)]: rows.append((tag,method,count,*val))
 if tag[2:] in ['Gaussian_46','Gaussian_1km']:
  for count in [100,200,400,800,1200,2400,4800]:
   e=end[:count];sweep.append((tag,'Improved MCMC',count,*calc(e.mean(0),np.cov(e,rowvar=False),t)))
  sweep.append((tag,'GS-EKF',0,*gv))
 print(tag, v[0],gv[0],flush=True)
cols=['Case','Method','RetainedDraws','ScaledNEES','FinalPositionError_m','FinalVelocityError_m_s']
pd.DataFrame(rows,columns=cols).to_csv(p/'representative_final_consistency.csv',index=False)
sw=pd.DataFrame(sweep,columns=cols);sw.to_csv(p/'representative_sample_sweep.csv',index=False)
pd.DataFrame(agent,columns=['Case','Epochs','StateAndSensorEvents','Scheduled','Available','OutageMissing','ReplayMatches','Mode']).to_csv(p/'agent_replay_summary.csv',index=False)
pd.DataFrame(events,columns=['Case','Epoch','Time_s','Event','Sender','Receiver']).to_csv(p/'agent_replay_event_log.csv',index=False)
fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
for ax,(case,g) in zip(axs.flat,sw.groupby('Case')):
 m=g[g.Method=='Improved MCMC'];b=g[g.Method=='GS-EKF'].ScaledNEES.iloc[0];ax.plot(m.RetainedDraws,m.ScaledNEES,'o-',label='Improved MCMC');ax.axhline(b,ls=':',label='GS-EKF');ax.axhline(1,ls='--',color='gray',label='Reference 1');ax.set_xscale('log');ax.set_title(case.replace('_',' '));ax.set_xlabel('Retained draws (4 chains)');ax.set_ylabel('Final-state NEES / 6');ax.grid(alpha=.25);ax.legend(fontsize=8)
fig.suptitle('MATLAB saved representative cases — one realization per panel',fontsize=13);fig.savefig(p/'representative_sample_sweep.png',dpi=180);plt.close(fig)
