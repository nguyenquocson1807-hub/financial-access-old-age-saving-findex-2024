# Reproduction script. Supply official WLD_2024_FINDEX_v03_M_STATA14 and GlobalFindexDatabase2025.csv.
# No respondent data are written to outputs; only aggregate statistical summaries.
import os
os.environ['OPENBLAS_NUM_THREADS']='2';os.environ['OMP_NUM_THREADS']='2'
import numpy as np,pandas as pd,glob,json,sys
from pathlib import Path
from scipy.special import expit,softmax
from scipy.stats import t,chi2,norm
from scipy.optimize import minimize
from scipy.linalg import pinvh
root=Path(sys.argv[1] if len(sys.argv)>1 else 'work'); out=Path(sys.argv[2] if len(sys.argv)>2 else 'work/results');out.mkdir(parents=True,exist_ok=True)
d=pd.read_stata(next(root.glob('*.dta')),convert_categoricals=False)
a=pd.read_csv(root/'aggregate.csv',low_memory=False)
a=a[(a.year==2024)&(a.group=='all')&a.codewb.isin(d.economycode.unique())].copy().set_index('codewb')
a['region']=a.regionwb24_hi.str.replace(' (excluding high income)','',regex=False);a['income']=a.incomegroupwb24
cols=['fin45a','fin17f','fin24aSD_ND','account_t_d','g20_any','fin37_38','save_any_t_d']
a=a.dropna(subset=cols[:2]).copy(); a['lm']=a.income!='High income'
# All-adult indicator construction only in economies with questionnaire coverage verified by published availability.
m=d[d.economycode.isin(a.index)].copy()
m['S']=(m.fin17f==1).astype(int);m['Y']=(m.fin45==1).astype(int)
m['A']=m.account; m['D']=m.anydigpayment; m['R']=m.fin24a.isin([2,3]).astype(int);m['P']=m.fin24a.isin([1,2,3]).astype(int);m['G']=m.saved
m['F']=(m.female==1).astype(int);m['agegroup']=pd.cut(m.age,[14,24,59,200],labels=['15–24','25–59','60+'])
m['age10']=(m.age-40)/10;m['age10sq']=m.age10**2
m['region']=m.economycode.map(a.region);m['income']=m.economycode.map(a.income);m['lm']=m.economycode.map(a.lm)
def rate(g,k):
 g=g[g[k].notna()&g.wgt.notna()&(g.wgt>0)];w=g.wgt.values;y=g[k].values
 if len(g)==0:return dict(n=0,w=0,neff=0,p=np.nan,se=np.nan)
 p=np.dot(w,y)/sum(w); eff=sum(w)**2/(w@w); se=np.sqrt(np.sum((w*(y-p))**2))/sum(w)*np.sqrt(len(w)/(len(w)-1))
 return dict(n=len(g),w=sum(w),neff=eff,p=p,se=se,lo=max(0,p-1.96*se),hi=min(1,p+1.96*se))
def wr(g,k):return rate(g,k)['p']
v=m[m.economycode=='VNM'].copy(); groups={'All':v,'15–24':v[v.agegroup=='15–24'],'25–59':v[v.agegroup=='25–59'],'60+':v[v.agegroup=='60+'],'50–59':v[v.age.between(50,59)],'Women':v[v.female==1],'Men':v[v.female==2],'Poorest 40%':v[v.inc_q<=2],'Richest 60%':v[v.inc_q>=3],'Primary or less':v[v.educ==1],'Secondary or more':v[v.educ.isin([2,3])],'In workforce':v[v.emp_in==1],'Out of workforce':v[v.emp_in==2],'Rural':v[v.urbanicity==1],'Urban':v[v.urbanicity==2]}
ind=['A','D','R','P','G','S','Y']
tab=pd.DataFrame([dict(group=g,indicator=k,**rate(z,k)) for g,z in groups.items() for k in ind]);tab.to_csv(out/'vn_rates.csv',index=False)
chk=tab[tab.group.isin(['15–24','25–59','60+'])].groupby('indicator').apply(lambda z: np.average(z.p,weights=z.w),include_groups=False)
assert np.max(abs(chk-tab[tab.group=='All'].set_index('indicator').p))<1e-8
contr=[]
for g1,g2 in [('60+','25–59'),('Poorest 40%','Richest 60%'),('Women','Men'),('Urban','Rural'),('Primary or less','Secondary or more'),('Out of workforce','In workforce')]:
 for k in ind:
  z1,z2=rate(groups[g1],k),rate(groups[g2],k); dif=z1['p']-z2['p'];se=np.hypot(z1['se'],z2['se']);contr.append(dict(group1=g1,group2=g2,indicator=k,diff=dif,se=se,p=2*norm.sf(abs(dif/se)),lo=dif-1.96*se,hi=dif+1.96*se))
pd.DataFrame(contr).to_csv(out/'vn_contrasts.csv',index=False)
# For coding validation compare micro estimates with published aggregates, not assume all versions agree.
rec=[]
for c,g in m.groupby('economycode'):
 r={'codewb':c,'n':len(g),'S':wr(g,'S'),'Y':wr(g,'Y'),'S_pub':a.loc[c,'fin17f'],'Y_pub':a.loc[c,'fin45a'],'Y_se':rate(g,'Y')['se']};rec.append(r)
rec=pd.DataFrame(rec).set_index('codewb'); a=a.join(rec)
a['complete90']=a[cols].notna().all(axis=1);a['complete86']=a.complete90&a.lm
a.to_csv(out/'country_audit.csv')
# OLS HC3 and t inference, optional WLS
reg=[];diags=[];crossmembers=[]
def dummy(z,col,ref=None):
 zz=pd.get_dummies(z[col],prefix=col,dtype=float)
 if ref is not None and col+'_'+ref in zz: zz=zz.drop(columns=col+'_'+ref)
 else: zz=zz.iloc[:,1:]
 return zz
def ols(z,name,features,region=False,income=False,weights=None,y='fin45a'):
 X=z[features].astype(float).copy()
 if region:X=X.join(dummy(z,'region'))
 if income:X=X.join(dummy(z,'income','Lower middle income'))
 X.insert(0,'constant',1.);x=X.values;yy=z[y].values;w=np.ones(len(z)) if weights is None else np.asarray(weights);w=w/w.mean()
 n,k=x.shape;rank=np.linalg.matrix_rank(x)
 if rank!=k: print('rank deficient',name,rank,k);return
 for j,code in enumerate(z.index):crossmembers.append(dict(model=name,codewb=code,regression_weight=w[j],outcome_value=yy[j]))
 xx=x*np.sqrt(w)[:,None];yyy=yy*np.sqrt(w);bread=np.linalg.inv(xx.T@xx);b=bread@(xx.T@yyy);e=yyy-xx@b;h=np.sum((xx@bread)*xx,axis=1);s=xx* (e/(1-h))[:,None];cov=bread@(s.T@s)@bread;se=np.sqrt(np.diag(cov));p=2*t.sf(abs(b/se),n-k);crit=t.ppf(.975,n-k);rsq=1-np.sum(e**2)/np.sum(w*(yy-np.average(yy,weights=w))**2);adj=1-(1-rsq)*(n-1)/(n-k);cook=e**2/(k*np.sum(e**2)/(n-k))*h/(1-h)**2
 for j,f in enumerate(X.columns):reg.append(dict(model=name,term=f,n=n,k=k,b=b[j],se=se[j],p=p[j],lo=b[j]-crit*se[j],hi=b[j]+crit*se[j],r2=rsq,adjr2=adj))
 if 'fin17f' in X:
  i=X.columns.get_loc('fin17f');vif=np.sum(w*(x[:,i]-np.average(x[:,i],weights=w))**2)*bread[i,i];diags.append(dict(model=name,vif=vif,cook=';'.join(z.index[cook>4/n]),leverage=';'.join(z.index[h>2*k/n]),maxcook=float(cook.max())))
 return b, cov, h,cook
f1=['fin17f'];f2=f1+['fin24aSD_ND','account_t_d','g20_any'];f3=f2+['fin37_38'];f4=f3+['save_any_t_d']
for nm,zz in [('All',a),('LMIC',a[a.lm])]:
 cc=zz[zz.complete90];ols(zz,nm+' M1',f1);ols(zz,nm+' M2',f2);ols(cc,nm+' M3',f3,income=True);ols(cc,nm+' M4',f4,income=True);ols(cc,nm+' M1 common',f1);ols(cc,nm+' M2 common',f2)
 if nm=='LMIC':
  ols(zz,nm+' region M1',f1,region=True,income=True);ols(cc,nm+' region M4',f4,region=True,income=True)
  ols(cc,nm+' drop account',[x for x in f4 if x!='account_t_d'],region=True,income=True);ols(cc,nm+' drop digital',[x for x in f4 if x!='g20_any'],region=True,income=True)
  for var in ['fin24aP','fin24aND']:
   ols(cc,nm+' replace resilience '+var,[var if x=='fin24aSD_ND' else x for x in f4],region=True,income=True)
  ols(zz,nm+' precision weighted M1',f1,weights=1/zz.Y_se**2);ols(zz,nm+' population weighted M1',f1,weights=zz.pop_adult);ols(zz.drop(index='CHN'),nm+' exclude China M1',f1); microz=zz.copy();microz['fin17f']=microz.S;microz['fin45a']=microz.Y;ols(microz,nm+' v03 micro rates M1',f1)
  zz=zz.copy();zz['logratio']=np.log(zz.fin45a/zz.fin45d);zz['logS']=np.log(zz.fin17f);ols(zz,nm+' log-ratio old/monthly',f1,region=True,income=True,y='logratio');ols(zz,nm+' log S',['logS'],region=True,income=True)
  zz['S2']=zz.fin17f**2;ols(zz,nm+' quadratic',['fin17f','S2'],region=True,income=True)
  _,_,h,cook=ols(zz,nm+' influence baseline',f1);ols(zz[(cook<=4/len(zz))&(h<=4/len(zz))],nm+' exclude flagged',f1)
  # pooled interaction, formal Wald
  cc=cc.copy();cc['S_low']=cc.fin17f*(cc.income=='Low income');cc['S_upper']=cc.fin17f*(cc.income=='Upper middle income');bi,cv,_,_=ols(cc,nm+' income interaction',f4+['S_low','S_upper'],region=True,income=True)
  ix=[len(f4)+1,len(f4)+2]; wald=bi[ix]@np.linalg.pinv(cv[np.ix_(ix,ix)])@bi[ix];print('income interaction Wald',wald,chi2.sf(wald,2))
# WDI code and year verification for newly downloaded sources; run only if all JSON valid
wd=['SP.POP.DPND.OL','SP.DYN.LE00.IN','NY.GDP.PCAP.PP.KD','SI.POV.GINI'];ctx=a.copy()
for code in wd:
 try:
  js=json.load(open(root/(code+'.json')))[1];j=pd.DataFrame([dict(codewb=x['countryiso3code'],year=int(x['date']),val=x['value']) for x in js if x['value'] is not None]).sort_values('year').drop_duplicates('codewb',keep='last').set_index('codewb')
  ctx[code]=j.val;ctx[code+'_year']=j.year
 except Exception as e: print('WDI not available',code,str(e)[:80])
if all(c in ctx for c in wd):
 ctx['logGDP']=np.log(ctx[wd[2]])
 full=ctx.loc[ctx.complete86].dropna(subset=wd);base=ctx.loc[ctx.complete86]
 ols(full,'LMIC WDI common baseline',f4,region=True,income=True)
 ols(full,'LMIC WDI full',f4+[wd[0],wd[1],'logGDP',wd[3]],region=True,income=True)
 yr=full[[c+'_year' for c in wd]].min(axis=1)>=2021;ols(full[yr],'LMIC WDI recent only',f4+[wd[0],wd[1],'logGDP',wd[3]],region=True,income=True)
 ctx[['countrynewwb','income','region']+sum([[c,c+'_year'] for c in wd],[])].to_csv(out/'wdi_audit.csv')
pd.DataFrame(reg).to_csv(out/'cross_reg.csv',index=False);pd.DataFrame(diags).to_csv(out/'cross_diag.csv',index=False);pd.DataFrame(crossmembers).to_csv(out/'cross_model_membership.csv',index=False)
for nm,z in [('98',a),('90',a[a.complete90]),('92',a[a.lm]),('86',a[a.complete86])]:
 z[cols].describe().T.to_csv(out/('desc_'+nm+'.csv'));z[cols].corr().to_csv(out/('corr_'+nm+'.csv'))
# Logit weighted IRLS; cluster by economy for international estimates, individual HC1 for VN.
logrows=[]; multrows=[]; micromembers=[]; multcoef=[]
def base(z,focus,fe=False,region=False,income=False,wb=False,extra=False):
 X=pd.DataFrame({'constant':1.,focus:z[focus].astype(float),'age10':z.age10,'age10sq':z.age10sq,'female':z.F,'workforce':(z.emp_in==1).astype(float)},index=z.index)
 for col in ['inc_q','educ']:X=X.join(dummy(z,col))
 if extra:X=X.join(z[['A','D','R']])
 if fe:X=X.join(dummy(z,'economycode'))
 if region:X=X.join(dummy(z,'region'))
 if income:X=X.join(dummy(z,'income','Lower middle income'))
 if wb:X['country_S']=z.economycode.map(a.S)
 return X.astype(float)
def clcov(X,score,bread,cluster):
 if cluster is None:
  meat=score.T@score; adj=len(X)/(len(X)-X.shape[1])
 else:
  s=pd.DataFrame(score).groupby(np.asarray(cluster)).sum().values;G=len(s);meat=s.T@s;adj=G/(G-1)*(len(X)-1)/(len(X)-X.shape[1])
 return bread@meat@bread*adj
def fitlog(z,name,y,focus='S',fe=False,region=False,income=False,wb=False,extra=False,cluster=True):
 X=base(z,focus,fe,region,income,wb,extra); x=X.values;yy=z[y].values;w=z.wgt.values.copy()
 if cluster:w=w/z.groupby('economycode').wgt.transform('sum').values
 w=w/w.mean();b=np.zeros(x.shape[1])
 for code,g in pd.DataFrame({'economycode':z.economycode.values,'original_wgt':z.wgt.values,'estimation_wgt':w}).groupby('economycode'):
  micromembers.append(dict(model=name,codewb=code,n=len(g),original_weight_sum=g.original_wgt.sum(),estimation_weight_sum=g.estimation_wgt.sum()))
 for i in range(60):
  mu=expit(x@b);q=np.clip(mu*(1-mu),1e-9,None);H=x.T@(x*(w*q)[:,None]);step=np.linalg.solve(H,x.T@(w*(yy-mu)));b+=step
  if np.max(abs(step))<1e-8:break
 else: raise RuntimeError('logit not converged '+name)
 mu=expit(x@b);bread=np.linalg.inv(x.T@(x*(w*mu*(1-mu))[:,None]));cv=clcov(x,x*(w*(yy-mu))[:,None],bread,z.economycode if cluster else None);df=z.economycode.nunique()-1 if cluster else len(z)-x.shape[1]; crit=t.ppf(.975,df)
 idx=X.columns.get_loc(focus); x1=x.copy();x0=x.copy();x1[:,idx]=1;x0[:,idx]=0;p1=expit(x1@b);p0=expit(x0@b);ame=np.average(p1-p0,weights=w);grad=(x1.T@(w*p1*(1-p1))-x0.T@(w*p0*(1-p0)))/w.sum();ase=np.sqrt(grad@cv@grad)
 for j,k in enumerate(X.columns):
  se=np.sqrt(max(cv[j,j],0));logrows.append(dict(model=name,term=k,n=len(z),countries=z.economycode.nunique(),b=b[j],se=se,p=2*t.sf(abs(b[j]/se),df) if se else np.nan,lo=b[j]-crit*se,hi=b[j]+crit*se,ame=ame if j==idx else np.nan,ame_se=ase if j==idx else np.nan,ame_lo=ame-crit*ase if j==idx else np.nan,ame_hi=ame+crit*ase if j==idx else np.nan))
 print(name,len(z),z.economycode.nunique(),'b',b[idx],'ame',ame,ase,flush=True)
 if wb:
  j=X.columns.get_loc('country_S'); contrast=np.zeros(len(b));contrast[idx]=1;contrast[j]=1; be=contrast@b; se=np.sqrt(contrast@cv@contrast);logrows.append(dict(model=name,term='between_S',n=len(z),countries=z.economycode.nunique(),b=be,se=se,p=2*t.sf(abs(be/se),df),lo=be-crit*se,hi=be+crit*se))
 return b,cv
z=m.dropna(subset=['age','inc_q','educ','emp_in','wgt']).copy();zz=z[z.lm];vv=z[z.economycode=='VNM']
fitlog(zz,'LMIC FE','Y',fe=True)
fitlog(zz,'LMIC within-between','Y',region=True,income=True,wb=True)
fitlog(z,'All eligible FE','Y',fe=True)
fitlog(zz[zz.fin45.isin(range(1,7))],'LMIC substantive FE','Y',fe=True)
fitlog(zz[zz.age.between(25,59)],'LMIC ages 25–59 FE','Y',fe=True)
fitlog(vv,'Viet Nam worry','Y',cluster=False)
fitlog(vv,'Viet Nam saving','S',focus='A',cluster=False)
fitlog(vv[vv.age.between(25,59)],'Viet Nam ages 25–59 worry','Y',cluster=False)
# Multinomial logit with category 4 (monthly expenses) reference, country means/regional controls; cluster sandwich.
def multinom(z):
 X=base(z,'S',region=True,income=True,wb=True);x=X.values;k=x.shape[1];classes=[1,2,3,5,6];yy=np.column_stack([(z.fin45==c).astype(float) for c in classes]);w=z.wgt.values/z.groupby('economycode').wgt.transform('sum').values;w=w/w.mean()
 for code,g in pd.DataFrame({'economycode':z.economycode.values,'original_wgt':z.wgt.values,'estimation_wgt':w}).groupby('economycode'):
  micromembers.append(dict(model='LMIC multinomial',codewb=code,n=len(g),original_weight_sum=g.original_wgt.sum(),estimation_weight_sum=g.estimation_wgt.sum()))
 def fun(b):
  P=softmax(np.c_[x@b.reshape(k,5),np.zeros(len(z))],axis=1)[:,:5];P0=1-P.sum(axis=1); loss=-(w*(np.sum(yy*np.log(np.maximum(P,1e-14)),axis=1)+(1-yy.sum(axis=1))*np.log(np.maximum(P0,1e-14)))).sum(); grad=x.T@(w[:,None]*(P-yy));return loss,grad.ravel()
 b=np.zeros((k,5))
 for it in range(35):
  P=softmax(np.c_[x@b,np.zeros(len(z))],axis=1)[:,:5]
  H=np.block([[x.T@(x*(w*P[:,i]*((i==j)-P[:,j]))[:,None]) for j in range(5)] for i in range(5)])
  grad=x.T@(w[:,None]*(P-yy))
  step=np.linalg.solve(H,grad.T.ravel()).reshape(5,k).T
  old=fun(b.ravel())[0];lr=1.
  while lr>1e-7 and fun((b-lr*step).ravel())[0]>old:lr/=2
  b-=lr*step
  if np.max(abs(lr*step))<1e-7:break
 else: raise RuntimeError('multinomial not converged')
 print('multi converged',it,flush=True)
 P=softmax(np.c_[x@b,np.zeros(len(z))],axis=1)[:,:5]
 # score and Hessian in category-major ordering for covariance
 H=np.block([[x.T@(x*(w*P[:,i]*((i==j)-P[:,j]))[:,None]) for j in range(5)] for i in range(5)])
 scores=np.concatenate([x*(w*(yy[:,i]-P[:,i]))[:,None] for i in range(5)],axis=1);bread=pinvh(H);cv=clcov(np.zeros((len(x),k*5)),scores,bread,z.economycode);df=z.economycode.nunique()-1;crit=t.ppf(.975,df)
 for i,c in enumerate(classes):
  for j,term in enumerate(X.columns):
   val=b[j,i];se=np.sqrt(max(cv[i*k+j,i*k+j],0));multcoef.append(dict(category=c,reference_category=4,term=term,n=len(z),countries=z.economycode.nunique(),df=df,b=val,se=se,p=2*t.sf(abs(val/se),df) if se else np.nan,lo=val-crit*se,hi=val+crit*se))
 j=X.columns.get_loc('S');x1=x.copy();x0=x.copy();x1[:,j]=1;x0[:,j]=0;p1=softmax(np.c_[x1@b,np.zeros(len(z))],axis=1);p0=softmax(np.c_[x0@b,np.zeros(len(z))],axis=1)
 for i,c in enumerate(classes+[4]):
  ame=np.average(p1[:,i]-p0[:,i],weights=w)
  gr=np.concatenate([(x1.T@(w*p1[:,i]*((i==h)-p1[:,h]))-x0.T@(w*p0[:,i]*((i==h)-p0[:,h])))/w.sum() for h in range(5)])
  se=np.sqrt(gr@cv@gr);multrows.append(dict(category=c,n=len(z),countries=z.economycode.nunique(),ame=ame,se=se,lo=ame-crit*se,hi=ame+crit*se,p=2*t.sf(abs(ame/se),df)))
pd.DataFrame(logrows).to_csv(out/'logit.csv',index=False)
multinom(zz[zz.fin45.isin(range(1,7))])
pd.DataFrame(logrows).to_csv(out/'logit.csv',index=False);pd.DataFrame(multrows).to_csv(out/'multinomial.csv',index=False)
pd.DataFrame(micromembers).to_csv(out/'individual_model_membership.csv',index=False);pd.DataFrame(multcoef).to_csv(out/'multinomial_coefficients.csv',index=False)
print('DONE',flush=True)
