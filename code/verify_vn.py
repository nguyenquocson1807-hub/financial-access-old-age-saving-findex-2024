import pandas as pd,numpy as np
a=pd.read_csv('Vietnam/age_detail.csv');b=pd.read_csv('Vietnam/check.csv')
assert len(a)==36 and np.allclose(a.yes_w/a.sum_w*100,a.pct) and np.allclose(a.sum_w**2/a.sum_w2,a.kish)
for r in b.itertuples():
 z=a[(a.population==r.population)&(a.indicator==r.indicator)]
 h=z[z.age!='All'];allrow=z[z.age=='All'].iloc[0]
 for col in ['yes','n','yes_w','sum_w','sum_w2']: assert abs(h[col].sum()-allrow[col])<1e-7
 assert abs(h.yes_w.sum()/h.sum_w.sum()*100-r.direct_pct)<1e-9
 if r.population=='All adults':assert abs(r.direct_pct-r.published_pct)<1e-9
print('Verified 36 estimates, 9 weighted reconstructions and 6 published rates.')
