import numpy as np, scipy.io as sio, zipfile, io, scipy.linalg as la
from numba import njit
from scipy.special import logsumexp
@njit
def rhs(x,mu,j2):
 r=x[:3]; rn=np.sqrt(np.sum(r*r)); a=-mu*r/rn**3
 if j2:
  z2=(r[2]/rn)**2;b=1.5*1.08262668e-3*mu*6378.137**2/rn**5
  a+=b*np.array([r[0]*(5*z2-1),r[1]*(5*z2-1),r[2]*(5*z2-3)])
 return np.concatenate((x[3:],a))
@njit
def prop(x,times,mu,j2):
 out=np.empty((len(times),6));last=0.
 for k in range(len(times)):
  dt=times[k]-last;n=max(1,int(np.ceil(dt/10)));h=dt/n
  for j in range(n):
   k1=rhs(x,mu,j2);k2=rhs(x+h*.5*k1,mu,j2);k3=rhs(x+h*.5*k2,mu,j2);k4=rhs(x+h*k3,mu,j2);x=x+h/6*(k1+2*k2+2*k3+k4)
  out[k]=x;last=times[k]
 return out

def run(a,seed=20261208):
 c,nm,data=a['c'],a['nm'],a['data'];prior=c['priorMean'];std=c['priorStd'];mask=data['available'].astype(bool);t=data['times'][mask];y=data['observations'][mask];w=np.atleast_1d(nm['weights']);w=w/w.sum();s=np.atleast_1d(nm['sigmas']);mu=c['mu'];j2=bool(c['useJ2']);
 def predict(z):return prop(prior+std*z,t,mu,j2)[:,:3]
 def lp(z):
  if np.linalg.norm((prior+std*z)[:3])<=c['earthRadius']:return -np.inf
  r=y-predict(z);return -.5*z@z+logsumexp(np.log(w)-3*np.log(s)-np.sum(r*r,axis=1)[:,None]/(2*s*s),axis=1).sum()
 def local(z):
  r=y-predict(z);terms=np.log(w)-3*np.log(s)-np.sum(r*r,axis=1)[:,None]/(2*s*s);resp=np.exp(terms-logsumexp(terms,axis=1)[:,None]);weights=np.sqrt(resp@(1/s**2));J=np.column_stack([((predict(z+np.eye(6)[j]*1e-4)-predict(z-np.eye(6)[j]*1e-4))/(2e-4)*weights[:,None]).ravel() for j in range(6)]);A=np.vstack((J,np.eye(6)));b=np.r_[(r*weights[:,None]).ravel(),-z];return A,b
 z=np.zeros(6)
 for i in range(30):
  A,b=local(z);step=np.linalg.lstsq(A,b,rcond=None)[0];old=lp(z)
  if np.linalg.norm(step)<1e-7:break
  for k in range(20):
   q=z+step*0.5**k
   if lp(q)>old:break
  else:break
  z=q
 A,b=local(z);R=la.qr(A,mode='economic')[1];L=np.linalg.solve(R,np.eye(6));rng=np.random.default_rng(seed);n=1500;burn=300;chains=np.empty((n,4,6));accept=[];df=12
 def logq(x):d=R@(x-z);return -(df+6)/2*np.log1p(d@d/df)
 for ch in range(4):
  x=z+L@rng.normal(size=6)*2;p=lp(x);count=0
  for it in range(n):
   indep=rng.random()<.8
   q=z+L@rng.normal(size=6)*np.sqrt(df/rng.chisquare(df)) if indep else x+L@rng.normal(size=6)*2.38/np.sqrt(6)
   v=lp(q);ratio=v-p+(logq(x)-logq(q) if indep else 0)
   if np.log(rng.random())<min(0,ratio):x=q;p=v;count+=it>=burn
   chains[it,ch]=prior+std*x
  accept.append(count/(n-burn))
 x=chains[burn:];n,m,d=x.shape;W=x.var(axis=0,ddof=1).mean(axis=0);B=n*x.mean(axis=0).var(axis=0,ddof=1);rhat=np.sqrt((((n-1)/n)*W+B/n)/W);ess=[]
 for j in range(6):
  a0=x[:,:,j]-x[:,:,j].mean(axis=0);den=np.sum(a0*a0,axis=0);rs=0
  for lag in range(1,201,2):
   rp=sum(np.mean(np.sum(a0[:-k]*a0[k:],axis=0)/np.maximum(den,np.finfo(float).tiny)) for k in [lag,lag+1]);
   if rp<0:break
   rs+=rp
  ess.append(min(n*m,n*m/max(1,1+2*rs)))
 xx=np.concatenate([x[:n//2],x[-n//2:]],axis=1);nn=len(xx);ww=xx.var(axis=0,ddof=1).mean(axis=0);bb=nn*xx.mean(axis=0).var(axis=0,ddof=1);sr=np.sqrt(((nn-1)/nn*ww+bb/nn)/ww)
 samples=x.transpose(1,0,2).reshape(-1,6);paths=np.stack([prop(v,data['times'],mu,j2) for v in samples[np.linspace(0,len(samples)-1,200).astype(int)]]);est=paths.mean(axis=0);err=np.linalg.norm(est[:,:3]-a['ref'][:,:3],axis=1)
 print('MAP',i,'lp',lp(z),'old chain max (diff const)',a['m']['logTrace'].max(),'accept',np.mean(accept),'Rhat',max(rhat),'split',max(sr),'ESS',min(ess),'RMSE',np.sqrt(np.mean(err**2)),'final',err[-1],flush=True)
 return np.mean(accept),max(rhat),max(sr),min(ess),np.sqrt(np.mean(err**2)),err[-1]
if __name__=='__main__':
 import csv,sys
 if len(sys.argv)<2: raise SystemExit('Usage: python reproduce_python_check.py results.zip [output.csv]')
 z=zipfile.ZipFile(sys.argv[1]);out=sys.argv[2] if len(sys.argv)>2 else 'python_check.csv'
 names=[f'{tag}_{case}' for case in ['Gaussian_1km','Gaussian_0p5km','Gaussian_46','GaussianMixture_95_5','Tracking_outage','Gaussian_181','Gaussian_2km','Gaussian_5km'] for tag in 'AB']
 with open(out,'w',newline='') as f:
  wr=csv.writer(f);wr.writerow(['Case','Acceptance','MaxRhat','MaxSplitRhat','MinESS','PositionRMSE_km','FinalError_km']);f.flush()
  for name in names:
   print(name,flush=True);a=sio.loadmat(io.BytesIO(z.read('results/20261207_142521_253/'+name+'.mat')),simplify_cells=True);wr.writerow([name,*run(a)]);f.flush()
