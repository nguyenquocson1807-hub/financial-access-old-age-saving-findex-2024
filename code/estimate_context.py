"""Re-estimate contextual models from attached WDI/ASPIRE, with complete-sample comparisons."""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
import pandas as pd,numpy as np,sys,json
from pathlib import Path
from scipy.stats import t
root=Path(sys.argv[1]);out=Path(sys.argv[2])
a=pd.read_csv(out/'country_audit.csv').set_index('codewb')
long=pd.read_csv(root/'eligible_context_long.csv')
wd=['SP.POP.DPND.OL','SP.DYN.LE00.IN','NY.GDP.PCAP.PP.KD','SI.POV.GINI']
asp=['per_si_allsi.cov_pop_tot','per_si_cp.cov_pop_tot','per_sa_sp.cov_pop_tot']
codes=wd+['NY.GDP.PCAP.PP.CD']+asp
f=['fin17f','fin24aSD_ND','account_t_d','g20_any','fin37_38','save_any_t_d']
macro=[wd[0],wd[1],'logGDP',wd[3]]
rows=[];members=[];skips=[];rng=np.random.default_rng(20261222)
def merged(lo=2018,hi=2024):
 z=a.copy();l=long[long.year.between(lo,hi)].sort_values('year').drop_duplicates(['country','code'],keep='last')
 for code in codes:
  k=l[l.code==code].set_index('country');z[code]=k.value;z[code+'_year']=k.year
 z['logGDP']=np.log(z[wd[2]]);z['logGDP_current']=np.log(z['NY.GDP.PCAP.PP.CD'])
 return z
def design(z,features,regional=True,income=True):
 X=z[features].astype(float).copy();X.insert(0,'constant',1.)
 if income:
  dum=pd.get_dummies(z.income,prefix='income',dtype=float);ref='income_Lower middle income'
  X=X.join(dum.drop(columns=ref) if ref in dum else dum.iloc[:,1:])
 if regional:X=X.join(pd.get_dummies(z.region,prefix='region',dtype=float).iloc[:,1:])
 return X
def hc3(x,y):
 B=np.linalg.inv(x.T@x);b=B@(x.T@y);e=y-x@b;h=np.einsum('ij,ij->i',x@B,x);s=x*(e/(1-h))[:,None];cov=B@(s.T@s)@B
 return b,np.sqrt(np.maximum(0,np.diag(cov))),h,e,cov
def fit(z,name,features,regional=True,income=True,boot=None):
 X=design(z,features,regional,income);x=X.values;y=z.fin45a.values;n,k=x.shape;df=n-k
 if df<3 or np.linalg.matrix_rank(x)!=k:
  skips.append(dict(model=name,n=n,k=k,reason='insufficient degrees of freedom or rank deficiency'));return
 b,se,h,e,cov=hc3(x,y)
 if h.max()>=1-1e-8 or not np.isfinite(se).all():
  skips.append(dict(model=name,n=n,k=k,reason='unit leverage or nonfinite HC3'));return
 r2=1-e@e/np.sum((y-y.mean())**2);adj=1-(1-r2)*(n-1)/df;crit=t.ppf(.975,df);wild=np.nan
 if (boot is None and n<=50) or boot:
  i=X.columns.get_loc('fin17f');xr=np.delete(x,i,axis=1);br=np.linalg.lstsq(xr,y,rcond=None)[0];yh=xr@br;er=y-yh;hr=np.einsum('ij,ij->i',xr@np.linalg.inv(xr.T@xr),xr);er/=np.sqrt(1-hr);ts=[]
  for j in range(999):
   bb,ss,*_=hc3(x,yh+er*rng.choice([-1,1],n));ts.append(bb[i]/ss[i])
  wild=(1+sum(abs(np.array(ts))>=abs(b[i]/se[i])))/1000
 for j,term in enumerate(X.columns):
  rows.append(dict(model=name,term=term,n=n,k=k,df=df,b=b[j],se=se[j],p=2*t.sf(abs(b[j]/se[j]),df),lo=b[j]-crit*se[j],hi=b[j]+crit*se[j],r2=r2,adjr2=adj,wild_p=wild if term=='fin17f' else np.nan))
 for c in z.index:members.append(dict(model=name,codewb=c))
 return b
z=merged()
# Under revised protocol, M5–M9 are explicitly built on region-adjusted M4.
base=z[z.complete86]
for name,ff in [('M5 old dependency',[wd[0]]),('M6 life expectancy',[wd[1]]),('M7 GDP and Gini',['logGDP',wd[3]]),('M8 all WDI',macro)]:
 s=base.dropna(subset=ff);fit(s,'LMIC '+name,f+ff)
s=base.dropna(subset=macro);fit(s,'LMIC M4 on M8 sample',f);fit(s,'LMIC M8 all WDI',f+macro) if False else None
for code,label in zip(asp,['All social insurance','Contributory pensions','Social pensions']):
 s=base.dropna(subset=macro+[code])
 fit(s,label+' common M8',f+macro)
 fit(s,label+' common M9',f+macro+[code])
 # 2021-2024 all years: explicit sensitivity, not silent loss of observations.
 recent=s[s[[c+'_year' for c in wd+[code]]].min(axis=1)>=2021]
 fit(recent,label+' recent M8',f+macro)
 fit(recent,label+' recent M9',f+macro+[code])
 # Lag adjustment on same sample, avoiding high-dimensional year dummies.
 s=s.copy();s['insurance_lag']=2024-s[code+'_year'];s['max_wdi_lag']=2024-s[[c+'_year' for c in wd]].min(axis=1)
 fit(s,label+' lag-adjusted M8',f+macro+['insurance_lag','max_wdi_lag'])
 fit(s,label+' lag-adjusted M9',f+macro+[code,'insurance_lag','max_wdi_lag'])
 # Reduced, explicitly exploratory no-region models when full recent/social-pension models fail.
 if len(recent)<=30:
  fit(recent,label+' recent no-region M8',f+macro,regional=False)
  fit(recent,label+' recent no-region M9',f+macro+[code],regional=False)
 if code==asp[2]:
  fit(s,label+' common no-region M8',f+macro,regional=False)
  fit(s,label+' common no-region M9',f+macro+[code],regional=False)
# WDI recent, and alternate GDP PPP current dollars, fixed sample comparison
recent=base[base[[c+'_year' for c in wd]].min(axis=1)>=2021].dropna(subset=macro)
fit(recent,'LMIC recent M8',f+macro)
s=base.dropna(subset=macro+['logGDP_current']);fit(s,'LMIC GDP common constant PPP',f+macro);fit(s,'LMIC GDP common current PPP',f+[wd[0],wd[1],'logGDP_current',wd[3]])
# Original-like all-income version, 2018–24 or 2018–23; no regional FE, common sample.
for lo,hi in [(2018,2024),(2018,2023)]:
 q=merged(lo,hi);q=q[q.complete90]
 for label,ff in [('M5',[wd[0]]),('M6',[wd[1]]),('M7',['logGDP',wd[3]]),('M8',macro)]:
  s=q.dropna(subset=ff);fit(s,f'All income {lo}-{hi} {label}',f+ff,regional=False)
 s=q.dropna(subset=macro+[asp[0]])
 fit(s,f'All income {lo}-{hi} M8 common',f+macro,regional=False)
 fit(s,f'All income {lo}-{hi} M9 common',f+macro+[asp[0]],regional=False)
# PCA: replace standardized account and digital by first PC (+ direction as access).
p=base.copy();U=p[['account_t_d','g20_any']];Z=(U-U.mean())/U.std(ddof=0);_,s,v=np.linalg.svd(Z,full_matrices=False);pc=v[0]*np.sign(v[0].sum());p['access_PC1']=Z.values@pc
fit(p,'LMIC access PCA', [i for i in f if i not in ['account_t_d','g20_any']]+['access_PC1'])
pd.DataFrame({'term':U.columns,'loading':pc,'mean':U.mean().values,'sd':U.std(ddof=0).values}).assign(explained_variance_share=s[0]**2/sum(s**2)).to_csv(out/'pca_loadings.csv',index=False)
# Nonparametric economy bootstrap for Gelbach point decomposition (common M1 -> regional M4).
X=design(base,f);x=X.values;y=base.fin45a.values;n,k=x.shape
def decomp(x,y):
 b=np.linalg.lstsq(x,y,rcond=None)[0];u=x[:,:2];v=np.linalg.lstsq(u,x[:,2:],rcond=None)[0][1];return v*b[2:]
point=decomp(x,y);B=[]
for i in range(1000):
 j=rng.integers(0,n,n);xb=x[j]
 if np.linalg.matrix_rank(xb)==k:B.append(decomp(xb,y[j]))
B=np.array(B);res=[]
for j,col in enumerate(X.columns[2:]):
 res.append((col,point[j],*np.quantile(B[:,j],[.025,.975])))
res.append(('TOTAL',point.sum(),*np.quantile(B.sum(axis=1),[.025,.975])))
pd.DataFrame(res,columns=['term','contribution','lo','hi']).assign(valid_draws=len(B)).to_csv(out/'gelbach_bootstrap.csv',index=False)
pd.DataFrame(rows).to_csv(out/'context_models.csv',index=False)
pd.DataFrame(members).to_csv(out/'context_model_membership.csv',index=False)
pd.DataFrame(skips,columns=['model','n','k','reason']).to_csv(out/'context_skipped.csv',index=False)
# Merge audit and analysis-ready economy-level dataset, all 98 eligible economies.
keep=['countrynewwb','region','income','lm','complete90','complete86','n','fin45a']+f+['fin24aP','fin24aND','pop_adult','S','Y','Y_se']+sum([[c,c+'_year'] for c in codes],[])+['logGDP','logGDP_current']
z[keep].to_csv(out/'merged_economy_data.csv')
context_terms=z[['countrynewwb','region','income']+sum([[c,c+'_year'] for c in codes],[])].copy();context_terms.to_csv(out/'context_years_full.csv')
mem=pd.crosstab(pd.DataFrame(members).codewb,pd.DataFrame(members).model).gt(0)
m=z[['countrynewwb','region','income','lm','complete90','complete86','n']].join(mem).fillna(False);m['eligible_98']=True;m['complete_case_individual_90']=m.lm&~m.index.isin(['CHN','LSO']);m.to_csv(out/'sample_membership.csv')
pd.DataFrame({'indicator':codes+['SDG_0131_SEX_SOC_RT / SEX_T / SOC_CONTIG_PENSION'],'unit':['percent working-age population','years','constant 2021 international dollars PPP','Gini index 0–100','current international dollars PPP','percent population covered','percent population covered','percent population covered','percent above statutory retirement age receiving pension'],'source':['WDI']*5+['ASPIRE']*3+['ILOSTAT'],'year_rule':['latest nonmissing 2018–2024']*9}).to_csv(out/'indicator_dictionary.csv',index=False)
r=pd.DataFrame(rows);print(r[r.term=='fin17f'][['model','n','df','b','se','p','wild_p']].to_string(index=False));print('SKIPPED',skips)
