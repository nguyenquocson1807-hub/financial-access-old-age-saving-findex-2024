from pathlib import Path
import numpy as np,pandas as pd,csv
from scipy.stats import t
out=Path('table_build');out.mkdir(exist_ok=True)
A=pd.read_csv('results/country_audit.csv');X=pd.read_csv('results/cross_reg.csv')
cols=['fin45a','fin17f','fin24aSD_ND','account_t_d','g20_any','save_any_t_d','fin37_38']
A[['codewb','countrynewwb','income','region','complete90','lm','complete86']+cols].to_csv(out/'economies.csv',index=False)
checks=[]
def write(n,rows):
 with open(out/(n+'.csv'),'w',encoding='utf-8-sig') as f:csv.writer(f).writerows(rows)
base=[['Sample','N','Term','β','HC3 SE','95% CI','p','R²','Adj. R²']]
for n,f,m in [(98,A,'All M1'),(90,A[A.complete90],'All M1 common'),(92,A[A.lm],'LMIC M1'),(86,A[A.complete86],'LMIC M1 common')]:
 z=f[cols[:-1] if n in [98,92] else cols];assert len(z)==n and not z.isna().any().any()
 d=z.describe().T;c=z.corr();d.to_csv(out/f'desc_{n}.csv');c.to_csv(out/f'corr_{n}.csv')
 write('2_'+str(n),[['Variable','N','Mean','SD','Min','Median','Max']]+[[k,n]+[f'{r[h]:.5f}' for h in ['mean','std','min','50%','max']] for k,r in d.iterrows()])
 write('3_'+str(n),[['Variable']+list(range(1,len(c)+1))]+[[str(i+1)+' '+k]+[f'{v:.4f}' for v in c[k]] for i,k in enumerate(c)])
 r=c.iloc[0,1];sx=d.iloc[1]['std'];sy=d.iloc[0]['std'];b=X[(X.model==m)&(X.term=='fin17f')].iloc[0];assert abs(b.b-r*sy/sx)<1e-10 and abs(b.r2-r*r)<1e-10
 checks.append([n,sx,sy,r,b.b,r*sy/sx,b.r2,r*r,10*b.b])
 for a in X[X.model==m].itertuples():base.append(['All' if n in [98,90] else 'LMIC',n,a.term,f'{a.b:.4f}',f'{a.se:.4f}',f'[{a.lo:.4f}, {a.hi:.4f}]','<0.001' if a.p<.001 else f'{a.p:.3f}',f'{a.r2:.4f}',f'{a.adjr2:.4f}'])
write('4',base);write('identities',[['N','sx','sy','r','beta','r sy/sx','R2','r squared','pp per 10pp']]+checks)
for group in ['All','LMIC']:
 models=[group+' M'+str(i) for i in range(1,5)]+(['LMIC region M4'] if group=='LMIC' else [])
 rows=[['Term','M1','M2','M3','M4']+(['M4 + region'] if len(models)>4 else [])]
 dfs=[X[X.model==m].set_index('term') for m in models]
 for g in dfs:
  f=A if group=='All' else A[A.lm];f=f[f.complete90] if g.n.iloc[0] in [86,90] else f
  w=f.join(pd.get_dummies(f.income,prefix='income',dtype=float)).join(pd.get_dummies(f.region,prefix='region',dtype=float));w['constant']=1
  a=w[g.index].to_numpy(float);y=f.fin45a.values;h=np.linalg.pinv(a);b=h@y;se=np.linalg.norm(h*((y-a@b)/(1-(a*h.T).sum(1))),axis=1)
  assert np.allclose(b,g.b) and np.allclose(se,g.se) and np.allclose(2*t.sf(abs(b/se),len(y)-len(b)),g.p)
 for term in dict.fromkeys(k for g in dfs for k in g.index):
  row=[term.replace('income_','Income: ').replace('region_','Region: ')]
  for g in dfs:
   if term not in g.index:row.append('—');continue
   q=g.loc[term];s='***' if q.p<.001 else '**' if q.p<.01 else '*' if q.p<.05 else '†' if q.p<.1 else ''
   row.append(f'{q.b:.4f}{s}\n({q.se:.4f})')
  rows.append(row)
 for key,label in [('n','N'),('r2','R²'),('adjr2','Adjusted R²')]:rows.append([label]+[str(int(g[key].iloc[0])) if key=='n' else format(g[key].iloc[0],'.4f') for g in dfs])
 write('5_'+group,rows)
print('Four OLS identities and nine model checks passed')
