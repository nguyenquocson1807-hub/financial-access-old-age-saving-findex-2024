# Run after analyze.py; reads only country-level derived results and World Bank API JSON.
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
import numpy as np,pandas as pd,sys,json
from pathlib import Path
from scipy.stats import t, chi2
from scipy.special import expit
root=Path(sys.argv[1] if len(sys.argv)>1 else 'work');out=Path(sys.argv[2] if len(sys.argv)>2 else 'work/results')
a=pd.read_csv(out/'country_audit.csv').set_index('codewb')
a=a[a.lm].copy()
def xmat(z,features,region=True,income=True):
 X=z[features].copy().astype(float);X.insert(0,'constant',1.)
 if region:X=X.join(pd.get_dummies(z.region,prefix='region',dtype=float).iloc[:,1:])
 if income:X=X.join(pd.get_dummies(z.income,prefix='income',dtype=float).drop(columns='income_Lower middle income'))
 return X
def fit(x,y):
 x=np.asarray(x);y=np.asarray(y);n,k=x.shape
 B=np.linalg.inv(x.T@x);b=B@x.T@y;e=y-x@b;h=np.sum((x@B)*x,axis=1);S=x*(e/(1-h))[:,None];V=B@S.T@S@B;se=np.sqrt(np.diag(V));return b,se,V,h,e
features=['fin17f','fin24aSD_ND','account_t_d','g20_any','fin37_38','save_any_t_d']; z=a[a.complete86].copy();X=xmat(z,features);y=z.fin45a.values
b,se,V,h,e=fit(X,y);n,k=X.shape
# Gelbach: baseline slope minus full slope decomposed as sum gamma_j * slope from Z_j on S
x=np.c_[np.ones(n),z.fin17f];slopes=np.linalg.lstsq(x,X.iloc[:,2:].values,rcond=None)[0][1]; contrib=pd.DataFrame({'term':X.columns[2:],'contribution_baseline_minus_full':slopes*b[2:]});contrib.to_csv(out/'gelbach.csv',index=False)
# RESET test and fractional logit, standardised prediction contrast of +0.10 in saving proportion, no clipping except >1 (none)
reset_x=np.c_[X,X.values@b**2 if False else (X.values@b)**2,(X.values@b)**3]
br,sr,vr,_,_=fit(reset_x,y);q=br[-2:]@np.linalg.inv(vr[-2:,-2:])@br[-2:];reset_p=chi2.sf(q,2)
xx=X.values; bf=np.zeros(k)
for i in range(50):
 m=expit(xx@bf);hess=xx.T@(xx*(m*(1-m))[:,None]);step=np.linalg.solve(hess,xx.T@(y-m));bf+=step
 if np.max(abs(step))<1e-9:break
m=expit(xx@bf);bread=np.linalg.inv(xx.T@(xx*(m*(1-m))[:,None]));score=xx*(y-m)[:,None];cov=bread@score.T@score@bread*n/(n-k);x1=xx.copy();x1[:,1]+=0.1;p1=expit(x1@bf);ame=np.mean(p1-m);grad=(x1.T@(p1*(1-p1))-xx.T@(m*(1-m)))/n;ase=np.sqrt(grad@cov@grad);crit=t.ppf(.975,n-k)
# Huber M-estimate (not MM), comparison only
bh=b.copy()
for i in range(100):
 e=y-xx@bh;scale=1.4826*np.median(abs(e-np.median(e)));w=np.minimum(1,1.345*scale/np.maximum(abs(e),1e-14));new=np.linalg.solve(xx.T@(xx*w[:,None]),xx.T@(y*w))
 if np.max(abs(new-bh))<1e-8:bh=new;break
 bh=new
rng=np.random.default_rng(20261222);bs=[]
for _ in range(1000):
 idx=rng.integers(0,n,n);xxb=xx[idx];yb=y[idx]
 if np.linalg.matrix_rank(xxb)==k:bs.append(np.linalg.lstsq(xxb,yb,rcond=None)[0][1])
loo=[np.linalg.lstsq(np.delete(xx,i,axis=0),np.delete(y,i),rcond=None)[0][1] for i in range(n)]
e=y-xx@b;bread=np.linalg.inv(xx.T@xx);s=xx*(e/np.sqrt(1-h))[:,None];hc2=np.sqrt(np.diag(bread@s.T@s@bread))[1]
summary={'reset_p':reset_p,'frac_ame_10pp':ame,'frac_lo':ame-crit*ase,'frac_hi':ame+crit*ase,'huber_b':bh[1],'bootstrap_n':len(bs),'bootstrap_lo':np.quantile(bs,.025),'bootstrap_hi':np.quantile(bs,.975),'loo_min':min(loo),'loo_max':max(loo),'hc2_se':hc2,'hc2_p':2*t.sf(abs(b[1]/hc2),n-k),'gelbach_sum':float(contrib.contribution_baseline_minus_full.sum()),'gelbach_check':float(np.linalg.lstsq(x,y,rcond=None)[0][1]-b[1])}

json.dump(summary,open(out/'extra.json','w'),indent=2)
print(summary,flush=True)
