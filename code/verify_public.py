"""Public-only checks (no Findex microdata needed). Verify files, samples, OLS and age reconciliation."""
import hashlib,csv
from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[1];R=ROOT/'data/derived'
for row in csv.DictReader((ROOT/'verification/SHA256SUMS.csv').open()):
 p=ROOT/row['path'];assert p.is_file() and hashlib.sha256(p.read_bytes()).hexdigest()==row['sha256'],row['path']
a=pd.read_csv(R/'country_audit.csv');x=pd.read_csv(R/'cross_reg.csv');q=pd.read_csv(R/'context_models.csv');l=pd.read_csv(R/'logit.csv');m=pd.read_csv(R/'multinomial.csv')
for nm,z in [('All M1',a),('LMIC M1',a[a.lm]),('All M1 common',a[a.complete90]),('LMIC M1 common',a[a.complete86])]:
 r=z.fin17f.corr(z.fin45a);b=r*z.fin45a.std()/z.fin17f.std();s=x[(x.model==nm)&(x.term=='fin17f')].iloc[0];assert np.isclose(b,s.b) and np.isclose(r*r,s.r2) and len(z)==s.n
for fname,d in [('cross_model_membership.csv',x),('context_model_membership.csv',q)]:
 z=pd.read_csv(R/fname).groupby('model').codewb.nunique();n=d.groupby('model').n.first();assert z.reindex(n.index).eq(n).all()
mem=pd.read_csv(R/'individual_model_membership.csv').groupby('model').n.sum();assert mem.reindex(l.groupby('model').n.first().index).eq(l.groupby('model').n.first()).all() and mem['LMIC multinomial']==m.n.iloc[0]
assert abs(m.ame.sum())<1e-10
age=pd.read_csv(R/'age_detail.csv')
assert np.allclose(age.pct,100*age.yes_w/age.sum_w) and np.allclose(age.kish,age.sum_w**2/age.sum_w2)
for _,z in age.groupby(['population','indicator']):
 assert np.isclose(z[z.age!='All'].contribution_pp.sum(),z[z.age=='All'].pct.iloc[0])
p=pd.read_csv(ROOT/'figures/Figure_02_points.csv');z=a[a.lm].set_index('codewb').loc[p.codewb]
assert len(p)==92 and p.codewb.is_unique and np.allclose(p.saving_percent,z.fin17f*100) and np.allclose(p.worry_percent,z.fin45a*100)
s=pd.read_csv(ROOT/'data/context/selected_context_latest.csv');z=pd.read_csv(R/'merged_economy_data.csv').set_index('codewb')
for code in s.code.unique():
 v=s[s.code==code].set_index('country').reindex(z.index)
 assert np.allclose(v.value,z[code],equal_nan=True) and np.allclose(v.year,z[code+'_year'],equal_nan=True)
 assert v.year.dropna().between(2018,2024).all()
print('PASS: public file checksums, four OLS identities, all model membership counts, age reconciliation, multinomial AME sum, Figure 2 points and eight contextual series.')
