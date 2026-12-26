"""ILO SDG 1.3.1 old-age pension coverage: matched-country contextual sensitivity.
Latest nonmissing total-sex estimate in 2018–2024; no extrapolation or imputation.
OLS with HC3, t(df), and null-restricted Rademacher wild bootstrap (999 draws).
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='2'
import sys, hashlib
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import t
inp=Path(sys.argv[1]);out=Path(sys.argv[2]); tables=Path(sys.argv[3]);tables.mkdir(parents=True,exist_ok=True)
raw=pd.read_csv(inp/'ilo/SDG_0131_SEX_SOC_RT_A.csv.gz',low_memory=False)
manifest=pd.read_csv(inp/'ilo/source_manifest.csv')
assert hashlib.sha256((inp/'ilo/SDG_0131_SEX_SOC_RT_A.csv.gz').read_bytes()).hexdigest()==manifest.loc[0,'sha256']
a=pd.read_csv(out/'merged_economy_data.csv').set_index('codewb')
q=raw[(raw.indicator=='SDG_0131_SEX_SOC_RT')&(raw.sex=='SEX_T')&(raw.classif1=='SOC_CONTIG_PENSION')&raw.time.between(2018,2024)&raw.ref_area.isin(a.index)&raw.obs_value.notna()].copy()
assert not q.duplicated(['ref_area','time']).any() and q.obs_value.between(0,100).all()
q=q.sort_values('time').drop_duplicates('ref_area',keep='last').set_index('ref_area')
a['pension_pct']=q.obs_value;a['pension_year']=q.time;a['pension_lag']=2024-a.pension_year
for k in ['source','obs_status','note_classif']:a['ilo_'+k]=q[k]
dic=pd.read_csv(inp/'ilo/ilo_code_dictionary.csv',keep_default_na=False)
src=dic[dic.dimension=='source'].set_index(['ref_area','code']).label
a['ilo_source_label']=[src.get((i,c),'') for i,c in a.ilo_source.items()]
a['ilo_partial_scope']=a.ilo_note_classif.fillna('').str.contains(r'C15:(?:6327|6330|6332|6565)')
a['ilo_missing_reason']=np.where(a.pension_pct.isna(),'No eligible nonmissing total-sex pension observation, 2018–2024','')
a['pension_10pp']=a.pension_pct/10
wd=['SP.POP.DPND.OL','SP.DYN.LE00.IN','NY.GDP.PCAP.PP.KD','SI.POV.GINI']
asp='per_si_allsi.cov_pop_tot'
f=['fin17f','fin24aSD_ND','account_t_d','g20_any','fin37_38','save_any_t_d']
macro=[wd[0],wd[1],'logGDP',wd[3]]
a['max_wdi_lag']=2024-a[[c+'_year' for c in wd]].min(axis=1)
a.to_csv(out/'ilo_economy_year.csv')
summary=a.groupby('pension_year',dropna=False).agg(n_focal=('fin17f','size'),n_complete_lmic=('complete86','sum')).reset_index()
summary.to_csv(out/'ilo_year_distribution.csv',index=False)
rows=[];members=[];skips=[]
def fit(z,name,feat,region=True):
 X=z[feat].astype(float).copy();X.insert(0,'constant',1.)
 inc=pd.get_dummies(z.income,prefix='income',dtype=float)
 X=X.join(inc.drop(columns='income_Lower middle income') if 'income_Lower middle income' in inc else inc.iloc[:,1:])
 if region:X=X.join(pd.get_dummies(z.region,prefix='region',dtype=float).iloc[:,1:])
 x=X.values;y=z.fin45a.values;n,k=x.shape;df=n-k
 if df<3 or np.linalg.matrix_rank(x)!=k:
  skips.append((name,n,k,'insufficient degrees of freedom or rank deficiency'));return
 P=np.linalg.pinv(x);h=np.einsum('ij,ji->i',x,P)
 if h.max()>=1-1e-8:
  skips.append((name,n,k,'unit leverage'));return
 def hc3(yy):
  b=P@yy;e=yy-x@b;se=np.sqrt((P**2)@((e/(1-h))**2));return b,e,se
 b,e,se=hc3(y);r2=1-e@e/np.sum((y-y.mean())**2);crit=t.ppf(.975,df)
 wild={};rng=np.random.default_rng(20261226)
 for c in ['fin17f','pension_10pp','saving_x_pension']:
  if c not in X:continue
  j=X.columns.get_loc(c);xr=np.delete(x,j,axis=1);pr=np.linalg.pinv(xr);yh=xr@(pr@y);hr=np.einsum('ij,ji->i',xr,pr);er=(y-yh)/np.sqrt(1-hr)
  ts=[]
  for _ in range(999):
   bb,_,ss=hc3(yh+er*rng.choice([-1.,1.],n));ts.append(bb[j]/ss[j])
  wild[c]=(1+np.sum(np.abs(ts)>=abs(b[j]/se[j])))/1000
 for j,c in enumerate(X.columns):
  rows.append(dict(model=name,term=c,n=n,k=k,df=df,b=b[j],se=se[j],p=2*t.sf(abs(b[j]/se[j]),df),lo=b[j]-crit*se[j],hi=b[j]+crit*se[j],r2=r2,adjr2=1-(1-r2)*(n-1)/df,wild_p=wild.get(c,np.nan),max_leverage=h.max(),pension_mean_pct=z.pension_pct.mean(),region_reference=sorted(z.region.unique())[0] if region else 'none',income_reference='Lower middle income' if 'Lower middle income' in z.income.values else sorted(z.income.unique())[0]))
 for c in z.index:members.append(dict(model=name,codewb=c))
base=a[a.complete86].dropna(subset=['pension_pct'])
fit(base,'ILO M4 common',f);fit(base,'ILO M4 + pension',f+['pension_10pp'])
w=base.dropna(subset=macro)
fit(w,'ILO M8 common',f+macro);fit(w,'ILO M9',f+macro+['pension_10pp'])
recent=w[(w.pension_year>=2021)&(w.max_wdi_lag<=3)]
fit(recent,'ILO recent M8',f+macro);fit(recent,'ILO recent M9',f+macro+['pension_10pp'])
fit(w,'ILO lag M8',f+macro+['max_wdi_lag','pension_lag']);fit(w,'ILO lag M9',f+macro+['max_wdi_lag','pension_lag','pension_10pp'])
p=w[~w.ilo_partial_scope]
fit(p,'ILO exclude scope-note M8',f+macro);fit(p,'ILO exclude scope-note M9',f+macro+['pension_10pp'])
j=w.dropna(subset=[asp])
fit(j,'Joint common M8',f+macro);fit(j,'Joint ASPIRE',f+macro+[asp]);fit(j,'Joint ILO',f+macro+['pension_10pp']);fit(j,'Joint both',f+macro+[asp,'pension_10pp'])
w=w.copy();w['saving_x_pension']=w.fin17f*(w.pension_pct-w.pension_pct.mean())/10
fit(w,'ILO M9 interaction',f+macro+['pension_10pp','saving_x_pension'])
allinc=a[a.complete90].dropna(subset=macro+['pension_pct'])
fit(allinc,'All-income ILO M8',f+macro,False);fit(allinc,'All-income ILO M9',f+macro+['pension_10pp'],False)
r=pd.DataFrame(rows);r.to_csv(out/'ilo_models.csv',index=False);pd.DataFrame(members).to_csv(out/'ilo_model_membership.csv',index=False);pd.DataFrame(skips,columns=['model','n','k','reason']).to_csv(out/'ilo_skipped.csv',index=False)
# Exact publication cells, complete coefficients also available in ilo_models.csv.
def cell(z,term):
 x=z[z.term==term]
 if x.empty:return '—'
 x=x.iloc[0];return f'{x.b:.4f} ({x.se:.4f})'
def fmt(z,term,col):
 x=z[z.term==term]
 return '—' if x.empty else f'{x.iloc[0][col]:.3f}'
def table(names,path):
 rr=[]
 for name in names:
  z=r[r.model==name]
  if z.empty:
   s=next(s for s in skips if s[0]==name);rr.append([name,s[1],'Not estimable','—','—','—','—','—','—']);continue
  rr.append([name,int(z.iloc[0].n),cell(z,'fin17f'),fmt(z,'fin17f','p'),cell(z,'pension_10pp'),fmt(z,'pension_10pp','p'),fmt(z,'fin17f','wild_p'),f'{z.iloc[0].r2:.3f}',f'{z.iloc[0].adjr2:.3f}'])
 pd.DataFrame(rr,columns=['Model','N','Saving b (HC3 SE)','Saving p','Pension b (HC3 SE)','Pension p','Saving wild p','R2','Adjusted R2']).to_csv(path,index=False)
table(['ILO M4 common','ILO M4 + pension','ILO M8 common','ILO M9','ILO recent M8','ILO recent M9','ILO lag M8','ILO lag M9'],tables/'Table_08a.csv')
table(['ILO exclude scope-note M8','ILO exclude scope-note M9','Joint common M8','Joint ASPIRE','Joint ILO','Joint both','All-income ILO M8','All-income ILO M9','ILO M9 interaction'],tables/'Table_A13.csv')
print(r[r.term.isin(['fin17f','pension_10pp','saving_x_pension'])][['model','term','n','b','se','p','wild_p']].to_string(index=False));print('SKIPPED',skips)
