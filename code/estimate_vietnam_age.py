import pandas as pd,numpy as np,sys
from pathlib import Path
o=Path('Vietnam');o.mkdir(exist_ok=True)
root=Path(sys.argv[1] if len(sys.argv)>1 else 'inputs')
v=pd.read_stata(next(root.glob('*.dta')),convert_categoricals=False).query("economycode=='VNM'").copy()
assert len(v)==1000 and v.age.ge(15).all() and v.wgt.gt(0).all()
v['asked']=(v.fin17a==1)|(v.fin17b==1)
assert (v.asked==v.fin17f.notna()).all()
v['ageband']=pd.cut(v.age,[14,24,59,200],labels=['15–24','25–59','60+'])
v['fin17f_yes']=v.fin17f.eq(1);v['fin45a']=v.fin45.eq(1);v['emergency']=v.fin24a.isin([2,3])
groups=list(v.groupby('ageband',observed=True))+[('All',v)]
spec={'account_t_d':'account','g20_any':'anydigpayment','fin24aSD_ND':'emergency','save_any_t_d':'saved','fin17f':'fin17f_yes','fin45a':'fin45a'}
rows=[];route=[]
for age,g in groups:
 route.append([age,len(g),g.saved.sum(),g.asked.sum(),g.fin17f.eq(1).sum(),g.fin17f.eq(2).sum(),(~g.asked).sum(),((~g.asked)&g.saved.eq(1)).sum(),g.fin45.isin([1,2,3,4,5,6]).sum()])
 for pop,h,ss in [('All adults',g,spec),('Formal filter',g[g.asked],{'fin17f':'fin17f_yes'}),('Any saver',g[g.saved.eq(1)],{'fin17f':'fin17f_yes'}),('Valid worry',g[g.fin45.isin(range(1,7))],{'fin45a':'fin45a'})]:
  for name,k in ss.items():
   w=h.wgt.to_numpy(float);y=h[k].to_numpy(float);n=len(w);assert np.isin(y,[0,1]).all()
   p=w@y/w.sum();se=np.linalg.norm(w*(y-p))/w.sum()*np.sqrt(n/(n-1))
   rows.append([pop,name,age,n,int(y.sum()),w.sum(),w@y,w@w,w.sum()**2/(w@w),100*p,100*se,100*max(0,p-1.96*se),100*min(1,p+1.96*se)])
a=pd.DataFrame(rows,columns='population indicator age n yes sum_w yes_w sum_w2 kish pct se_pp low high'.split())
a['share']=a.sum_w/a.groupby(['population','indicator']).sum_w.transform('max');a['contribution_pp']=a.share*a.pct
a.to_csv(o/'age_detail.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(route,columns='age n any_saver formal_filter yes no skip skip_any_saver valid_fin45'.split()).to_csv(o/'routing.csv',index=False,encoding='utf-8-sig')
pub=pd.read_csv(root/'aggregate.csv',low_memory=False).query("year==2024 and group=='all' and codewb=='VNM'").iloc[0]
check=[]
for (pop,k),z in a.groupby(['population','indicator']):
 total=z.iloc[-1].pct;rec=z.iloc[:3].contribution_pp.sum();assert abs(rec-total)<1e-10
 check.append([pop,k,rec,total,rec-total,pub[k]*100 if pop=='All adults' else None])
pd.DataFrame(check,columns=['population','indicator','reconstructed_pct','direct_pct','difference_pp','published_pct']).to_csv(o/'check.csv',index=False)
print(a[a.indicator.isin(['fin17f','fin45a'])][['population','indicator','age','n','yes','sum_w','kish','pct','contribution_pp']].round(4).to_string(index=False))
