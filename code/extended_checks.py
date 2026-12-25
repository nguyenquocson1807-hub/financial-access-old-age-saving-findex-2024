"""Supplementary estimates: all-adult Viet Nam subgroup denominators/adjusted margins,
same-sample regressions, diagnostics, robustness and exploratory pension interactions.
Sources: original microdata, official Findex aggregates and selected contextual data.
No individual records are exported.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
import numpy as np,pandas as pd
from pathlib import Path
from scipy.special import expit
from scipy.stats import t,chi2,f
from scipy.optimize import brentq
from numpy.linalg import matrix_rank,lstsq,pinv
R=Path('results');OUT=Path('paper_outputs/supplement');OUT.mkdir(exist_ok=True,parents=True)
rng=np.random.default_rng(20261225)
def save(name,records,cols=None):pd.DataFrame(records,columns=cols).to_csv(OUT/(name+'.csv'),index=False)
v=pd.read_stata(next(Path('inputs').glob('*.dta')),columns=['economycode','age','female','emp_in','inc_q','educ','wgt','urbanicity','account','anydigpayment','fin24a','saved','fin17a','fin17b','fin17f','fin45'],convert_categoricals=False).query("economycode=='VNM'").copy()
v['S']=v.fin17f.eq(1).astype(int);v['Y']=v.fin45.eq(1).astype(int);v['A']=v.account;v['D']=v.anydigpayment;v['R']=v.fin24a.isin([2,3]).astype(int);v['P']=v.fin24a.isin([1,2,3]).astype(int);v['G']=v.saved
groups={'All':v,'15–24':v[v.age.between(15,24)],'25–59':v[v.age.between(25,59)],'60+':v[v.age>=60],'50–59':v[v.age.between(50,59)],'Women':v[v.female==1],'Men':v[v.female==2],'Poorest 40%':v[v.inc_q<=2],'Richest 60%':v[v.inc_q>=3],'Primary or less':v[v.educ==1],'Secondary or more':v[v.educ.isin([2,3])],'In workforce':v[v.emp_in==1],'Out of workforce':v[v.emp_in==2],'Rural':v[v.urbanicity==1],'Urban':v[v.urbanicity==2]}
rows=[]
for g,z in groups.items():
 for k in ['A','D','R','P','G','S','Y']:
  z1=z[z[k].notna()&z.wgt.gt(0)];w=z1.wgt.values;y=z1[k].values;n=len(w);p=w@y/w.sum();se=np.linalg.norm(w*(y-p))/w.sum()*np.sqrt(n/(n-1));rows.append([g,k,n,int(y.sum()),w.sum(),w@y,w@w,w.sum()**2/(w@w),p,se,max(0,p-1.96*se),min(1,p+1.96*se)])
save('VN_subgroup_full_precision',rows,'group indicator n yes sum_w yes_w sum_w2 kish rate se lo hi'.split())
# Delta-method average marginal effects. Age is average derivative per year (accounting for age squared);
# binary and categorical variables are standardized discrete contrasts, all on model-specific weighted sample.
v=v.dropna(subset=['age','inc_q','educ','emp_in','wgt']).copy()
def model(z,label,y,focus):
 a=(z.age-40)/10
 X=pd.DataFrame({'constant':1.,focus:z[focus].astype(float),'age10':a,'age10sq':a*a,'female':z.female.eq(1).astype(float),'workforce':z.emp_in.eq(1).astype(float)},index=z.index)
 for c in ['inc_q','educ']:X=X.join(pd.get_dummies(z[c],prefix=c,dtype=float).iloc[:,1:])
 x=X.values;w=z.wgt.to_numpy(float);w=w/w.mean();yy=z[y].values;n,k=x.shape;df=n-k
 b=np.zeros(k)
 for _ in range(60):
  mu=expit(x@b);H=x.T@(x*(w*np.clip(mu*(1-mu),1e-9,None))[:,None]);step=np.linalg.solve(H,x.T@(w*(yy-mu)));b+=step
  if np.max(np.abs(step))<1e-8:break
 else:raise RuntimeError('nonconvergence')
 mu=expit(x@b);bread=np.linalg.inv(x.T@(x*(w*mu*(1-mu))[:,None]));score=x*(w*(yy-mu))[:,None];cov=bread@score.T@score@bread*n/df;crit=t.ppf(.975,df)
 def contrast(term,x0,x1,scale=1):
  p0=expit(x0@b);p1=expit(x1@b);effect=np.average((p1-p0)/scale,weights=w);grad=(x1.T@(w*p1*(1-p1))-x0.T@(w*p0*(1-p0)))/w.sum()/scale;se=np.sqrt(grad@cov@grad);return [label,y,term,n,df,effect,se,effect-crit*se,effect+crit*se,2*t.sf(abs(effect/se),df)]
 for c in X.columns:
  if c in [focus,'female','workforce'] or c.startswith(('inc_q_','educ_')):
   x0=x.copy();x1=x.copy();j=X.columns.get_loc(c)
   if c.startswith(('inc_q_','educ_')):
    pref=c.rsplit('_',1)[0]+'_';jj=[i for i,name in enumerate(X.columns) if name.startswith(pref)];x0[:,jj]=0;x1[:,jj]=0
   x0[:,j]=0;x1[:,j]=1;ame.append(contrast(c,x0,x1))
 x0=x.copy();x1=x.copy();j=X.columns.get_loc('age10');l=X.columns.get_loc('age10sq');eps=1e-4
 for mat,sign in [(x0,-1),(x1,1)]:mat[:,j]+=sign*eps/10;mat[:,l]=mat[:,j]**2
 ame.append(contrast('age: average derivative per year',x0,x1,2*eps))
 for j,c in enumerate(X.columns):
  se=np.sqrt(cov[j,j]);coef.append([label,y,c,n,df,b[j],se,b[j]-crit*se,b[j]+crit*se,2*t.sf(abs(b[j]/se),df)])
ame=[];coef=[]
model(v,'Viet Nam worry','Y','S');model(v,'Viet Nam saving','S','A');model(v[v.age.between(25,59)],'Viet Nam ages 25–59 worry','Y','S')
save('VN_adjusted_marginal_effects',ame,'model outcome contrast n df ame se lo hi p'.split());save('VN_adjusted_coefficients',coef,'model outcome term n df b se lo hi p'.split())
old=pd.read_csv(R/'logit.csv');new=pd.DataFrame(ame,columns='model outcome contrast n df ame se lo hi p'.split())
for mod,k in [('Viet Nam worry','S'),('Viet Nam saving','A'),('Viet Nam ages 25–59 worry','S')]:
 a=old[(old.model==mod)&(old.term==k)].iloc[0];b=new[(new.model==mod)&(new.contrast==k)].iloc[0];assert np.isclose(a.ame,b.ame) and np.isclose(a.ame_se,b.se)
# Robustness on exactly specified samples. Coefficients use HC3 and two-sided t.
A=pd.read_csv(R/'country_audit.csv').set_index('codewb');A=A[A.lm];Z=A[A.complete86].copy()
features=['fin17f','fin24aSD_ND','account_t_d','g20_any','fin37_38','save_any_t_d']
reg=[];members=[];flags=[];stats=[];joint=[];bootrows=[];mmrows=[]
def design(z,terms,region=True,income=False):
 x=z[terms].copy().astype(float);x.insert(0,'constant',1.)
 if income:x=x.join(pd.get_dummies(z.income,prefix='income',dtype=float).drop(columns='income_Lower middle income'))
 if region:x=x.join(pd.get_dummies(z.region,prefix='region',dtype=float).drop(columns='region_East Asia & Pacific'))
 return x
def est(X,y,weights=None):
 x=np.asarray(X,float);y=np.asarray(y,float);n,k=x.shape;w=np.ones(n) if weights is None else np.asarray(weights,float);w=w/w.mean();xw=x*np.sqrt(w)[:,None];yw=y*np.sqrt(w)
 assert matrix_rank(xw)==k
 h=pinv(xw);b=h@yw;e=yw-xw@b;lev=np.sum(xw*h.T,axis=1);cov=(h*(e/(1-lev)))@(h*(e/(1-lev))).T;se=np.sqrt(np.diag(cov));r2=1-e@e/np.sum(w*(y-np.average(y,weights=w))**2);cook=e**2/(k*(e@e)/(n-k))*lev/(1-lev)**2
 return b,se,cov,lev,cook,r2
def fit(z,name,terms,region=True,income=False,weights=None,y='fin45a'):
 X=design(z,terms,region,income);n,k=X.shape;df=n-k
 b,se,cov,h,cook,r2=est(X,z[y],weights);crit=t.ppf(.975,df)
 for j,c in enumerate(X.columns):reg.append([name,c,n,k,df,b[j],se[j],2*t.sf(abs(b[j]/se[j]),df),b[j]-crit*se[j],b[j]+crit*se[j],r2,1-(1-r2)*(n-1)/df])
 for c,wt in zip(z.index,np.ones(n) if weights is None else weights):members.append([name,c,wt])
 return X,b,se,cov,h,cook
for scope in ['LMIC','All income']:
 zz=Z if scope=='LMIC' else pd.read_csv(R/'country_audit.csv').set_index('codewb').query('complete90')
 for i,k in enumerate([1,4,5,6],1):fit(zz,f'{scope} common-sample M{i}',features[:k],region=scope=='LMIC',income=i>=3)
for i,k in enumerate([1,4,5,6],1):
 z=A if i<3 else Z;terms=features[:k];inc=i>=3;name=f'Regional M{i}'
 X,b,se,cov,h,cook=fit(z,name,terms,income=inc);n,p=X.shape;df=n-p;idx=X.columns.get_loc('fin17f')
 for code,c,l in zip(z.index,cook,h):flags.append([name,code,c,l,c>4/n,l>2*p/n])
 keep=(cook<=4/n)&(h<=2*p/n);fit(z.loc[keep],name+' omit flagged',terms,income=inc)
 fit(z,name+' precision WLS',terms,income=inc,weights=1/z.Y_se**2);fit(z,name+' adult population WLS',terms,income=inc,weights=z.pop_adult)
 # Nonparametric economy bootstrap, with invalid draws excluded and count retained.
 vals=[];x=X.values;y=z.fin45a.values
 for _ in range(999):
  j=rng.integers(0,n,n)
  if matrix_rank(x[j])==p:vals.append(lstsq(x[j],y[j],rcond=None)[0][idx])
 loo=[lstsq(np.delete(x,j,axis=0),np.delete(y,j),rcond=None)[0][idx] for j in range(n)]
 bootrows.append([name,n,len(vals),b[idx],*np.quantile(vals,[.025,.975]),min(loo),max(loo)])
 # Robust S-initialized MM sensitivity; deterministic random elemental starts, fixed robust S scale,
 # Tukey bisquare (c=1.5476 for S with b=0.5; c=4.685 for final M).
 def rho(u,c):return np.where(np.abs(u)<c,1-(1-(u/c)**2)**3,1.)
 def scale(e):
  return brentq(lambda s:np.mean(rho(e/s,1.54764))-.5,1e-9,max(1.,max(abs(e))*10))
 def irls(beta,s,c,update_scale=False):
  for _ in range(120):
   e=y-x@beta
   if update_scale:s=scale(e)
   wt=np.maximum(1-(e/(s*c))**2,0)**2
   if matrix_rank(x*np.sqrt(wt)[:,None])<p:return beta,s,False
   bb=lstsq(x*np.sqrt(wt)[:,None],y*np.sqrt(wt),rcond=None)[0]
   if np.max(np.abs(bb-beta))<1e-8:return bb,s,True
   beta=bb
  return beta,s,False
 starts=[b]
 for _ in range(300):
  j=rng.choice(n,p,replace=False)
  if matrix_rank(x[j])==p:starts.append(lstsq(x[j],y[j],rcond=None)[0])
 seeds=sorted([(scale(y-x@bb),j) for j,bb in enumerate(starts)])[:10];cand=[]
 for s,j in seeds:
  bb,ss,ok=irls(starts[j],s,1.54764,True);cand.append((scale(y-x@bb),bb,ok))
 ss,bb,ok=min(cand,key=lambda z:z[0]);bm,_,conv=irls(bb,ss,4.685,False)
 mmrows.append([name,n,ss,bm[idx],bool(ok),bool(conv),len(starts),'Exploratory S-initialized MM; point estimate only'])
 # Focal VIF and design rank.
 vif=np.sum((x[:,idx]-x[:,idx].mean())**2)*np.linalg.inv(x.T@x)[idx,idx];stats.append([name,n,p,df,matrix_rank(x),vif,sum(cook>4/n),sum(h>2*p/n)])
# Explicit tests for transformations. S and Y are in proportions.
zz=Z.assign(log_S=np.log(Z.fin17f),logit_S=np.log(Z.fin17f/(1-Z.fin17f)),S_squared=Z.fin17f**2,log_wealth=np.log(Z.fin45a/Z.fin45d))
for term in ['log_S','logit_S']:
 fit(zz,'Regional M4 '+term,[term]+features[1:],income=True)
fit(zz,'Regional M4 quadratic',['fin17f','S_squared']+features[1:],income=True)
fit(zz,'Regional M4 log ratio old/monthly',features,income=True,y='log_wealth')
# Explore coverage moderation, explicitly not causal. Same observations for each pair.
P=pd.read_csv(R/'merged_economy_data.csv').set_index('codewb');P=P[P.complete86]
macro=['SP.POP.DPND.OL','SP.DYN.LE00.IN','logGDP','SI.POV.GINI']
for code in ['per_si_allsi.cov_pop_tot','per_si_cp.cov_pop_tot']:
 z=P.dropna(subset=macro+[code]).copy();z['coverage_10pp_centered']=(z[code]-z[code].mean())/10;z['saving_x_coverage']=z.fin17f*z.coverage_10pp_centered
 fit(z,code+' same sample no interaction',features+macro+['coverage_10pp_centered'],income=True)
 fit(z,code+' exploratory interaction',features+macro+['coverage_10pp_centered','saving_x_coverage'],income=True)
save('Economy_robustness_coefficients',reg,'model term n k df b se p lo hi r2 adjr2'.split());save('Economy_robustness_membership',members,'model codewb weight'.split());save('Economy_influence_flags',flags,'model codewb cooks_distance leverage cook_flag leverage_flag'.split());save('Economy_diagnostics',stats,'model n k df rank focal_vif cook_flags leverage_flags'.split());save('Economy_bootstrap',bootrows,'model n valid_draws estimate lo hi loo_min loo_max'.split());save('Economy_robust_MM',mmrows,'model n scale coefficient_saving S_converged MM_converged initial_full_rank_starts note'.split())
print('Extended checks: ',len(ame),'Viet Nam adjusted AMEs;',len(reg),'economy regression coefficients;',len(mmrows),'MM sensitivity fits')
# Full fractional-logit coefficients and standardized +10 percentage-point contrast for saving.
x=design(Z,features,income=True).values;names=design(Z,features,income=True).columns;y=Z.fin45a.values;n,k=x.shape;df=n-k;beta=np.zeros(k)
for _ in range(60):
 mu=expit(x@beta);step=np.linalg.solve(x.T@(x*(mu*(1-mu))[:,None]),x.T@(y-mu));beta+=step
 if np.max(abs(step))<1e-9:break
mu=expit(x@beta);bread=np.linalg.inv(x.T@(x*(mu*(1-mu))[:,None]));score=x*(y-mu)[:,None];cv=bread@score.T@score@bread*n/df;se=np.sqrt(np.diag(cv));crit=t.ppf(.975,df)
save('Fractional_logit_coefficients',[[nm,n,df,bb,ss,2*t.sf(abs(bb/ss),df),bb-crit*ss,bb+crit*ss] for nm,bb,ss in zip(names,beta,se)],'term n df b se p lo hi'.split())
x1=x.copy();x1[:,1]+=.1;p1=expit(x1@beta);ame=np.mean(p1-mu);grad=(x1.T@(p1*(1-p1))-x.T@(mu*(1-mu)))/n;ase=np.sqrt(grad@cv@grad)
save('Fractional_logit_margin',[['+10 pp formally saved for old age',n,df,ame,ase,ame-crit*ase,ame+crit*ase,2*t.sf(abs(ame/ase),df)]],'contrast n df ame se lo hi p'.split())
# Wald test of two pooled income interactions, based on HC3 covariance.
z=Z.assign(S_low=Z.fin17f*Z.income.eq('Low income'),S_upper=Z.fin17f*Z.income.eq('Upper middle income'))
X=design(z,features+['S_low','S_upper'],income=True);bb,ss,cv,*_=est(X,z.fin45a);jj=[X.columns.get_loc(c) for c in ['S_low','S_upper']];w=bb[jj]@np.linalg.pinv(cv[np.ix_(jj,jj)])@bb[jj]
save('Income_interaction_joint_Wald',[[len(z),2,w,chi2.sf(w,2)]],'n df chi_square p'.split())
# Evidence about older-wave series, not proof that differently worded indicators do not exist.
a=pd.read_csv('inputs/aggregate.csv',low_memory=False);a=a[(a.group=='all')&a.incomegroupwb24.notna()];wave=a.groupby('year').agg(economies=('codewb','nunique'),formal_old_age_saving_nonmissing=('fin17f','count'),top_worry_nonmissing=('fin45a','count')).reset_index();wave['both_exact_series_nonmissing']=a.assign(both=a.fin17f.notna()&a.fin45a.notna()).groupby('year').both.sum().values;wave.to_csv(OUT/'Findex_exact_series_by_wave.csv',index=False)
# Small-sample exploratory interaction tests: wild-bootstrap null imposed on tested coefficient.
wild=[];rngw=np.random.default_rng(20261226)
for code in ['per_si_allsi.cov_pop_tot','per_si_cp.cov_pop_tot']:
 z=P.dropna(subset=macro+[code]).copy();z['coverage_10pp_centered']=(z[code]-z[code].mean())/10;z['saving_x_coverage']=z.fin17f*z.coverage_10pp_centered
 X=design(z,features+macro+['coverage_10pp_centered','saving_x_coverage'],income=True);x=X.values;y=z.fin45a.values;n,k=x.shape
 beta,se,*_=est(x,y)
 for term in ['saving_x_coverage']:
  j=X.columns.get_loc(term);xr=np.delete(x,j,axis=1);h=pinv(xr);yh=xr@(h@y);er=(y-yh)/np.sqrt(1-np.sum(xr*h.T,axis=1));ts=[]
  for _ in range(999):
   bb,ss,*_=est(x,yh+er*rngw.choice([-1,1],n));ts.append(bb[j]/ss[j])
  wild.append([code,term,n,n-k,beta[j],se[j],2*t.sf(abs(beta[j]/se[j]),n-k),(1+sum(np.abs(ts)>=abs(beta[j]/se[j])))/1000,999])
save('Pension_interaction_wild_bootstrap',wild,'indicator term n df b se t_p wild_p draws'.split())
