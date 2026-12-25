import numpy as np,pandas as pd
from scipy.stats import t
from pathlib import Path
o=Path('sample_build');o.mkdir(exist_ok=True)
read=lambda n:pd.read_csv('results/'+n+'.csv')
a=read('country_audit').set_index('codewb')
s=pd.read_csv('inputs/aggregate.csv',low_memory=False);s=s[(s.year==2024)&(s.group=='all')].set_index('codewb')
ids=pd.read_stata(next(Path('inputs').glob('*.dta')),columns=['economycode'],convert_categoricals=False).economycode.unique()
assert len(ids)==140 and set(s[s.incomegroupwb24.notna()].index)-set(ids)=={'ARE'}
assert set(s.loc[ids].dropna(subset=['fin17f','fin45a']).index)==set(a.index)
fig=a.loc[a.lm,['fin17f','fin45a']].rename(columns={'fin17f':'saving_percent','fin45a':'worry_percent'})*100;assert len(fig)==92 and fig.index.is_unique
for v,k in [('fin17f','saving_percent'),('fin45a','worry_percent')]:assert np.allclose(s.loc[fig.index,v]*100,fig[k])
q=s[(s.fin17f>=.25)&s.fin45a.between(.17,.175)][['countrynewwb','fin17f','fin45a']].copy();q['in_Figure_2']=q.index.isin(fig.index);q.to_csv(o/'figure_audit.csv')
b=s[['countrynewwb','incomegroupwb24','regionwb24_hi','fin17f','fin45a']].copy();b['matched']=b.index.isin(ids);b['status']=np.select([s.incomegroupwb24.isna(),~b.matched,~b.index.isin(a.index),s.incomegroupwb24.eq('High income')],['aggregate','no microdata','missing focal rates','sensitivity only'],'LMIC')
m=read('context_model_membership');x=read('cross_model_membership');l=read('individual_model_membership')
for df in [m,x,l]:assert set(df.codewb)<=set(a.index)
for prefix in ['L','S']:
 for i in range(1,10):
  if i<5:df=x;name=('LMIC' if prefix=='L' else 'All')+' M'+str(i)
  else:
   df=m;name=(['LMIC M5 old dependency','LMIC M6 life expectancy','LMIC M7 GDP and Gini','LMIC M8 all WDI','All social insurance common M9'][i-5] if prefix=='L' else 'All income 2018-2024 M'+str(i)+(' common' if i==9 else ''))
  b[prefix+str(i)]=b.index.isin(df[df.model==name].codewb)
b['individual']=b.index.isin(l[l.model=='LMIC FE'].codewb);b.to_csv(o/'selection.csv')
print(b.iloc[:,-19:].sum());print(b.loc[ids].incomegroupwb24.value_counts())
print(b[b.L1&~b.L3].index.tolist())
print(pd.crosstab(b[b.S1].incomegroupwb24,b[b.S1].S4))
results=[];rank=[]
v=['fin17f','fin24aSD_ND','account_t_d','g20_any','fin37_38','save_any_t_d']
for i in range(1,5):
 for group in ['L','S']:
  z=a[a.index.isin(b[b[group+str(i)]].index)];w=z[v[:[1,4,5,6][i-1]]].copy();w.insert(0,'constant',1.)
  if i>=3:w=w.join(pd.get_dummies(z.income,prefix='income',dtype=float).drop(columns='income_Lower middle income'))
  w=w.join(pd.get_dummies(z.region,prefix='region',dtype=float).drop(columns='region_East Asia & Pacific'))
  X=w.values;y=z.fin45a.values;n,k=X.shape;rank.append([group,i,n,k,np.linalg.matrix_rank(X)])
  if group=='S':
   if i>=3:assert (w['region_High income']==w['income_High income']).all()
   continue
  assert np.linalg.matrix_rank(X)==k
  h=np.linalg.pinv(X);beta=h@y;e=y-X@beta;se=np.linalg.norm(h*(e/(1-(X*h.T).sum(1))),axis=1);r=1-e@e/((y-y.mean())@(y-y.mean()))
  for nm,u,f in zip(w.columns,beta,se):results.append([i,n,k,nm,u,f,2*t.sf(abs(u/f),n-k),r,1-(1-r)*(n-1)/(n-k)])
d=pd.DataFrame(results,columns='model n k term b se p r2 adjr2'.split());d.to_csv(o/'regional.csv',index=False);pd.DataFrame(rank,columns=['sample','M','n','columns','rank']).to_csv(o/'rank.csv',index=False);print(rank);print(d[d.term=='fin17f'])
for i in [4]:
 g=read('cross_reg');g=g[g.model=='LMIC region M'+str(i)].set_index('term');assert np.allclose(g.b,d[d.model==i].set_index('term').loc[g.index,'b'])
