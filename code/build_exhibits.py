"""Build the paper's numbered exhibit CSVs and figures from a fresh estimation run.
Run in the analysis working directory after estimate and age/sample audit scripts.
No Word file or manually entered estimates are required.
"""
from pathlib import Path
import csv,json
import numpy as np,pandas as pd
from scipy.stats import t
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path('results'); OUT=Path('paper_outputs'); T=OUT/'tables'; F=OUT/'figures'
for p in (T,F):p.mkdir(parents=True,exist_ok=True)
def read(n):return pd.read_csv(R/(n+'.csv'))
A=read('country_audit');X=read('cross_reg');Q=read('context_models');L=read('logit');M=read('multinomial');V=read('vn_rates');C=read('vn_contrasts')
def write(n,rows):
 with (T/(n+'.csv')).open('w',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(rows)
def cp(n,source):
 rows=list(csv.reader(open(source,encoding='utf-8-sig')));write(n,rows)
def pv(x):return '<0.001' if x<.001 else f'{x:.3f}'
def co(r):return [f'{r.b:.4f}',f'{r.se:.4f}',f'[{r.lo:.4f}, {r.hi:.4f}]',pv(r.p)]
def pp(x):return f'{100*x:.2f}'
def ci(a,b):return f'[{100*a:.2f}, {100*b:.2f}]'
def star(p):return '***' if p<.001 else '**' if p<.01 else '*' if p<.05 else '†' if p<.1 else ''
def order(df,models):return pd.concat([df[df.model==x] for x in models],ignore_index=True)
# Main tables 1, 2, 3, 4, 5. Table 1 is the study's fixed variable dictionary (nonestimated).
cp('Table_01','table1_definitions.csv')
for name,f in [('Table_02_panel_A1','2_98'),('Table_02_panel_A2','2_90'),('Table_03_panel_A','3_98'),('Table_03_panel_B','3_90'),('Table_04','4'),('Table_05_panel_A','5_All'),('Table_05_panel_B','5_LMIC')]:cp(name,Path('table_build')/(f+'.csv'))
gs=['All','Poorest 40%','Richest 60%','Women','Men','Primary or less','Secondary or more','Out of workforce','In workforce','Rural','Urban','50–59']
ind=['A','D','R','G','S','Y']
piv=V.pivot(index='group',columns='indicator',values='p').loc[gs,ind]
write('Table_02_panel_B',[['Group','Account','Digital','Emergency¹','Any saving','Old-age saving²','Top worry']]+[[g]+[pp(z) for z in piv.loc[g]] for g in gs])
age=pd.read_csv('Vietnam/age_detail.csv');chk=pd.read_csv('Vietnam/check.csv')
def agepanel(a,conditional=False):
 rows=[['Indicator / base','Age','n','Yes','Σw','Kish n','Rate %','Approx. 95% CI']]
 for _,z in a.groupby(['population','indicator'],sort=False):
  for r in z.itertuples():rows.append([r.population if conditional else r.indicator,r.age,r.n,r.yes,f'{r.sum_w:.3f}',f'{r.kish:.2f}',f'{r.pct:.2f}',f'[{r.low:.2f}, {r.high:.2f}]'])
 return rows
write('Table_02a_panel_A',agepanel(age[age.population=='All adults']))
rows=[['Indicator','15–24 pp','25–59 pp','60+ pp','Sum %','Direct %','Published %']]
for r in chk[chk.population=='All adults'].itertuples():
 z=age[(age.indicator==r.indicator)&(age.population=='All adults')];rows.append([r.indicator]+[f'{v:.4f}' for v in list(z.contribution_pp[:3])+[r.reconstructed_pct,r.direct_pct,r.published_pct]])
write('Table_02a_panel_B',rows);write('Table_02a_panel_C',agepanel(age[age.population!='All adults'],True))
d=pd.read_csv('sample_build/regional.csv')
rows=[['Term','M1','M2','M3','M4']]
for term in d.term.unique():
 row=[term.replace('region_','Region: ').replace('income_','Income: ')]
 for i in range(1,5):
  g=d[(d.model==i)&(d.term==term)]
  if g.empty:row.append('—')
  else:
   u=g.iloc[0];row.append(f'{u.b:.4f}{star(u.p)}\n({u.se:.4f})')
 rows.append(row)
for k,nm in [('n','N'),('r2','R²'),('adjr2','Adjusted R²')]:rows.append([nm]+[str(int(v)) if k=='n' else f'{v:.4f}' for v in d.groupby('model')[k].first()])
write('Table_05_panel_C',rows)
mods6=['LMIC region M1','LMIC region M4','LMIC drop account','LMIC drop digital','LMIC replace resilience fin24aP','LMIC replace resilience fin24aND','LMIC precision weighted M1','LMIC population weighted M1','LMIC exclude China M1','LMIC v03 micro rates M1','LMIC exclude flagged','LMIC WDI common baseline','LMIC WDI full','LMIC WDI recent only']
z=order(X[X.term=='fin17f'],mods6)
write('Table_06',[['Specification','N','β','HC3 SE','p']]+[[r.model.replace('LMIC ','') if r.model!='LMIC region M1' else 'M1 + region and income',r.n,f'{r.b:.4f}',f'{r.se:.4f}',pv(r.p)] for r in z.itertuples()])
e=json.load(open(R/'extra.json'));g=read('cross_diag').set_index('model').loc['LMIC region M4']
write('Table_07',[['Diagnostic','Estimate or economy codes'],['Focal VIF',round(g.vif,3)],['Cook > 4/N',g.cook],['Leverage > 2k/N',g.leverage],['Leave-one-out range',str(round(e['loo_min'],4))+' to '+str(round(e['loo_max'],4))],['HC2 p',round(e['hc2_p'],4)],['Bootstrap 95% interval',str(round(e['bootstrap_lo'],4))+' to '+str(round(e['bootstrap_hi'],4))],['RESET p',round(e['reset_p'],4)]])
mods8=['LMIC M5 old dependency','LMIC M6 life expectancy','LMIC M7 GDP and Gini','LMIC M4 on M8 sample','LMIC M8 all WDI','LMIC recent M8','All social insurance common M8','All social insurance common M9','Contributory pensions common M9','All social insurance lag-adjusted M8','All social insurance lag-adjusted M9']
labels8=['M5: dependency','M6: life expectancy','M7: GDP and Gini','M4 on M8 sample','M8: all WDI','M8: reference years ≥2021','M8 on M9 sample','M9: all social insurance','M9: contributory pensions','M8: lag-adjusted','M9: lag-adjusted']
write('Table_08',[['Specification','N','df','β','HC3 SE','t p','Wild p']]+[[nm,r.n,r.df,f'{r.b:.4f}',f'{r.se:.4f}',pv(r.p),'—' if pd.isna(r.wild_p) else f'{r.wild_p:.3f}'] for nm,r in zip(labels8,order(Q[Q.term=='fin17f'],mods8).itertuples())])
z=X[(X.model=='LMIC income interaction')&X.term.isin(['fin17f','S_low','S_upper'])]
write('Table_09',[['Term','N','β','HC3 SE','95% CI','p']]+[[{'fin17f':'Reference slope','S_low':'Low minus reference','S_upper':'Upper-middle minus reference'}[r.term],r.n]+co(r) for r in z.itertuples()])
v=['account_t_d','g20_any','fin24aSD_ND'];K=[];KM=[]
for name,y,x in [('K1','fin17f',v),('K2','fin17f',v+['fin37_38']),('K3','fin45a',['save_any_t_d']+v)]:
 z=A.dropna(subset=x+[y]);w=z[x].copy()
 if name=='K2':w=w.join(pd.get_dummies(z.income,dtype=float).drop(columns='Lower middle income'))
 w.insert(0,'constant',1);a=w.to_numpy(float);b=z[y].to_numpy();h=np.linalg.pinv(a);beta=h@b;se=np.linalg.norm(h*((b-a@beta)/(1-(a*h.T).sum(1))),axis=1);df=len(z)-len(beta);p=2*t.sf(abs(beta/se),df)
 for nm,bb,s,ppv in zip(w,beta,se,p):K.append([name,y,len(z),df,nm,bb,s,ppv,bb-t.ppf(.975,df)*s,bb+t.ppf(.975,df)*s])
 KM.extend([[name,c] for c in z.codewb])
k=pd.DataFrame(K,columns=['Model','Outcome','N','df','Term','b','se','p','lo','hi']);k.to_csv(R/'auxiliary_models.csv',index=False);pd.DataFrame(KM,columns=['model','codewb']).to_csv(R/'auxiliary_model_membership.csv',index=False)
write('Table_10',[['Model','Outcome','N','Term','β','HC3 SE','p']]+[[r.Model,r.Outcome,r.N,r.Term,f'{r.b:.4f}',f'{r.se:.4f}',pv(r.p)] for r in k.itertuples()])
mods11=['LMIC FE','LMIC within-between','LMIC substantive FE','LMIC ages 25–59 FE','All eligible FE','Viet Nam worry','Viet Nam ages 25–59 worry']
write('Table_11',[['Model','n','Countries','Logit β','SE','AME (pp)','95% CI (pp)','p (β)']]+[[r.model,f'{r.n:,}',r.countries,f'{r.b:.4f}',f'{r.se:.4f}',pp(r.ame),ci(r.ame_lo,r.ame_hi),pv(r.p)] for r in order(L[L.term=='S'],mods11).itertuples()])
mn={1:'Old age',2:'Business',3:'Medical costs',4:'Monthly expenses',5:'School/education',6:'Other'}
write('Table_12',[['Concern','AME (pp)','95% CI (pp)','p']]+[[mn[r.category],pp(r.ame),ci(r.lo,r.hi),pv(r.p)] for r in M.sort_values('category').itertuples()])
write('Table_13',[['Term','β','SE','95% CI','p']]+[[r.term]+co(r) for r in L[(L.model=='LMIC within-between')&L.term.isin(['S','between_S'])].itertuples()])
def regappend(name,models,labels):
 gs=[Q[Q.model==m].set_index('term') for m in models];rows=[['Term']+labels]
 for term in dict.fromkeys(t for g in gs for t in g.index):
  # Keep the manuscript's variable labels.
  row=[term.replace('income_','Income: ').replace('region_','Region: ')]
  for g in gs:
   if term not in g.index:row.append('—')
   else:
    r=g.loc[term];row.append(f'{r.b:.3f}{star(r.p)}\n({r.se:.3f})')
  rows.append(row)
 for k,nm in [('n','N'),('df','df'),('r2','R²'),('adjr2','Adjusted R²')]:rows.append([nm]+[str(int(g[k].iloc[0])) if k in ['n','df'] else f'{g[k].iloc[0]:.3f}' for g in gs])
 write(name,rows)
regappend('Table_A01',mods8[:3]+[mods8[4]],['M5','M6','M7','M8'])
regappend('Table_A02',mods8[6:9],['M8 common','M9 insurance','M9 pension'])
ages=['15–24','25–59','60+','All'];labels={'A':'Account ownership','D':'Digital payments','R':'Emergency funds: not/somewhat difficult','P':'Emergency funds: possible','G':'Any saving','S':'Formal saving and saving for old age','Y':'Old age as top financial worry'}
rows=[['Indicator','Age','%','Approx. 95% CI','n','Σ weights','Kish n']]
for k in labels:
 for g in ages:
  z=V[(V.group==g)&(V.indicator==k)].iloc[0];rows.append([labels[k] if g=='15–24' else '',g,pp(z.p),ci(z.lo,z.hi),int(z.n),f'{z.w:.1f}',f'{z.neff:.1f}'])
write('Table_A03',rows)
write('Table_A04',[['Comparison','Outcome','Difference','Approx. 95% CI','p']]+[[z.group1+' minus '+z.group2,'Saving' if z.indicator=='S' else 'Top worry',pp(z.diff),ci(z.lo,z.hi),pv(z.p)] for z in C[C.indicator.isin(['S','Y'])].itertuples()])
df=read('indicator_dictionary');write('Table_A05',[df.columns.tolist()]+df.values.tolist())
write('Table_A06',[['Model','Term','β','HC3 SE','95% CI','p']]+[[r.model,r.term]+co(r) for r in X[X.model.isin(['All M1','All M2','All M3','All M4'])].itertuples()])
sel=pd.read_csv('sample_build/selection.csv');agg=pd.read_csv('inputs/aggregate.csv',low_memory=False).query("year==2024 and group=='all'")
n=sel.filter(regex='^[LS][1-9]$').sum();micro=pd.read_stata(next(Path('inputs').glob('*.dta')),columns=['economycode'],convert_categoricals=False)
mem=read('individual_model_membership')
assert len(micro.economycode.unique())==int(sel.matched.sum())
write('Table_A07',[['Stage','Economies','Respondents / note'],['Public microdata v03',micro.economycode.nunique(),f'{len(micro):,}'],['Published 2024 all-adult rows matched to microdata',int(sel.matched.sum()),'No aggregates'],['Both focal indicators available',len(A),f'{A.n.sum():,} respondents'],['Primary LMIC sample',n.L1,f'{A[A.lm].n.sum():,} respondents'],['Individual model: complete covariates',mem.query("model=='LMIC FE'").codewb.nunique(),f'{mem.query("model==\'LMIC FE\'").n.sum():,} respondents'],['Aggregate model: complete financial covariates',n.L4,'16 low, 37 lower-middle, 33 upper-middle income'],['WDI complete / ASPIRE common subset',f'{n.L8} / {n.L9}','Contextual sensitivities'],['Viet Nam',1,f"{len(micro[micro.economycode=='VNM']):,}; adjusted n={mem.query('model==\'Viet Nam worry\'').n.sum():,}"]])
counts=sel.incomegroupwb24.value_counts();real=sel[sel.incomegroupwb24.notna()];matched=real[real.matched]
write('Sample_flow',[['Selection step','All incomes','LMIC','High income'],['Published rows, including 12 aggregates',len(agg),'—','—'],['↓ Exclude 12 aggregates',len(real),sum(real.incomegroupwb24!='High income'),sum(real.incomegroupwb24=='High income')],['↓ Match v03 codes (exclude ARE)',len(matched),sum(matched.incomegroupwb24!='High income'),sum(matched.incomegroupwb24=='High income')]]+[[label,n['S'+i],n['L'+i],n['S'+i]-n['L'+i]] for i,label in [('1','↓ Require both focal rates (M1–M2)'),('4','↓ Require transfer/pension data (M3–M4)'),('8','↓ Require all WDI controls (M8)'),('9','↓ Add ASPIRE insurance coverage (M9)')]])
def models(r,p):
 ix=[i for i in range(1,10) if r[p+str(i)]]
 return '—' if not ix else '1–'+str(max(ix)) if ix==list(range(1,max(ix)+1)) else ','.join(map(str,ix))
rows=[['Code','Economy','Income','Region','L','S','I']]
for _,r in real.sort_values('codewb').iterrows():
 reg=r.regionwb24_hi.split(' (')[0];reg={'High income':'HI','East Asia & Pacific':'EAP','Europe & Central Asia':'ECA','Latin America & Caribbean':'LAC','Middle East & North Africa':'MNA','South Asia':'SAS','Sub-Saharan Africa':'SSA'}.get(reg,reg)
 rows.append([r.codewb,r.countrynewwb,{'Low income':'L','Lower middle income':'LM','Upper middle income':'UM','High income':'H'}[r.incomegroupwb24],reg,models(r,'L'),models(r,'S'),'Yes' if r.individual else '—'])
write('Table_A08',rows)
q=pd.read_csv('sample_build/figure_audit.csv')
write('Table_A09',[['Code','Source label','Saving','Top worry','Plotted']]+[[r.codewb,r.countrynewwb,f'{100*r.fin17f:.3f}',f'{100*r.fin45a:.3f}','Yes' if r.in_Figure_2 else 'No'] for r in q.itertuples()])
# Figures and exact plotting data. Figure 1 adds confidence intervals to the original bare bars.
fig1=V[(V.group=='All')&V.indicator.isin(ind)].set_index('indicator').loc[ind].reset_index();fig1['label']=['Account ownership','Digital payments','Emergency: no/some difficulty','Any saving','Formal old-age saving','Old age as top worry']
for c in ['p','lo','hi','se']:fig1[c+'_percent']=fig1[c]*100
fig1.to_csv(F/'Figure_01_data.csv',index=False)
fig,ax=plt.subplots(figsize=(8,4.2));ax.barh(fig1.label,fig1.p_percent,color='#31769C',xerr=[fig1.p_percent-fig1.lo_percent,fig1.hi_percent-fig1.p_percent],capsize=3);ax.invert_yaxis();ax.set_xlim(0,100);ax.set_xlabel('% of adults aged 15+ (approximate 95% CI)');ax.set_title('Viet Nam, 2024 (n = 1,000)');ax.grid(axis='x',alpha=.22);fig.tight_layout();fig.savefig(F/'Figure_01.png',dpi=220);plt.close(fig)
z=A[A.lm].copy();points=z[['codewb','countrynewwb','income','region','fin17f','fin45a']].rename(columns={'fin17f':'saving_percent','fin45a':'worry_percent'});points[['saving_percent','worry_percent']]*=100
points.to_csv(F/'Figure_02_points.csv',index=False);x=points.saving_percent.to_numpy();y=points.worry_percent.to_numpy();xx=np.linspace(min(x),max(x),120);b=np.linalg.lstsq(np.c_[np.ones(len(x)),x],y,rcond=None)[0]
smooth=[]
for t0 in xx:
 dist=np.abs(x-t0);bw=np.partition(dist,int(.65*len(x)))[int(.65*len(x))];w=np.maximum(1-(dist/max(bw,1e-8))**3,0)**3;design=np.c_[np.ones(len(x)),x-t0];smooth.append(np.linalg.lstsq(design*np.sqrt(w)[:,None],y*np.sqrt(w),rcond=None)[0][0])
lines=pd.DataFrame({'saving_percent':xx,'ols_fitted_worry_percent':b[0]+b[1]*xx,'local_linear_fitted_worry_percent':smooth});lines.to_csv(F/'Figure_02_fitted_lines.csv',index=False)
fig,ax=plt.subplots(figsize=(8,5));ax.scatter(x,y,s=21,alpha=.7,color='#54798D');ax.plot(xx,lines.ols_fitted_worry_percent,label='OLS',color='#203E61');ax.plot(xx,smooth,label='Local-linear smoother',color='#B35F22',ls='--');vn=points[points.codewb=='VNM'];ax.scatter(vn.saving_percent,vn.worry_percent,c='#B22222',s=70,label='Viet Nam');ax.set(xlabel='Formally saved for old age (% of adults)',ylabel='Old age as top financial worry (% of adults)',title='92 low- and middle-income economies, 2024');ax.legend(frameon=False);ax.grid(alpha=.2);fig.tight_layout();fig.savefig(F/'Figure_02.png',dpi=220);plt.close(fig)
# Appendix Ridge: standardized predictors, centered outcome, unpenalized intercept.
ridge=[];fig,axs=plt.subplots(1,3,figsize=(12,4.5))
for ax,model in zip(axs,['M2','M3','M4']):
 terms=X[X.model.eq('All '+model)].term.tolist()[1:];w=A.join(pd.get_dummies(A.income,prefix='income',dtype=float))[terms+['fin45a']].dropna();y=w.pop('fin45a');aa=((w-w.mean())/w.std(ddof=0)).values
 for alpha in np.logspace(-3,3,81):
  for nm,bb in zip(terms,np.linalg.solve(aa.T@aa+alpha*np.eye(len(terms)),aa.T@(y-y.mean()))):ridge.append([model,alpha,nm,bb])
 for nm in terms:
  q=[r for r in ridge if r[0]==model and r[2]==nm];ax.semilogx([r[1] for r in q],[r[3] for r in q],label=nm)
 ax.set_title(model+' (N='+str(len(w))+')');ax.set_xlabel('Penalty');ax.axhline(0,color='grey',lw=.5)
axs[0].set_ylabel('Coefficient per predictor SD');fig.legend(*axs[-1].get_legend_handles_labels(),loc='lower center',ncol=3,fontsize=8);fig.tight_layout(rect=[0,.2,1,1]);fig.savefig(F/'Figure_A01.png',dpi=220);plt.close(fig);pd.DataFrame(ridge,columns=['model','alpha','term','b']).to_csv(F/'Figure_A01_data.csv',index=False)
rows=[]
for k,off,label in [('S',-.12,'Formal saving and saving for old age'),('Y',.12,'Old age as top financial worry')]:
 for i,g in enumerate(ages[:3]):
  r=V[(V.group==g)&(V.indicator==k)].iloc[0];rows.append([g,k,label,int(r.n),r.w,r.neff,i+off,r.p*100,r.lo*100,r.hi*100])
f=pd.DataFrame(rows,columns='age indicator indicator_label n sum_weights neff x_position estimate_percent ci_lower_percent ci_upper_percent'.split());f.to_csv(F/'Figure_A02_data.csv',index=False)
fig,ax=plt.subplots(figsize=(7,4.2))
for k in ['S','Y']:
 z=f[f.indicator==k];ax.errorbar(z.x_position,z.estimate_percent,yerr=[z.estimate_percent-z.ci_lower_percent,z.ci_upper_percent-z.estimate_percent],marker='o',capsize=4,label=z.indicator_label.iloc[0],ls='none')
ax.set_xticks(range(3),ages[:3]);ax.set_ylabel('% of adults (approximate 95% CI)');ax.set_xlabel('Age group');ax.legend(frameon=False);ax.grid(axis='y',alpha=.2);fig.tight_layout();fig.savefig(F/'Figure_A02.png',dpi=220);plt.close(fig)
print('Built',len(list(T.glob('*.csv'))),'table panels and',len(list(F.glob('*.png'))),'figures.')
