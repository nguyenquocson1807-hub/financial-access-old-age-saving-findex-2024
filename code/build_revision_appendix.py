"""Regenerate Tables A10–A12 from full-precision outputs, without individual record export.
Usage: python code/build_revision_appendix.py --supplement tables/supplement --derived data/derived --output /tmp/appendix
During full reproduction, input paths are paper_outputs/supplement and results.
"""
import argparse, csv
from pathlib import Path
import pandas as pd
a=argparse.ArgumentParser();a.add_argument('--supplement',type=Path,default=Path('paper_outputs/supplement'));a.add_argument('--derived',type=Path,default=Path('results'));a.add_argument('--output',type=Path,default=Path('paper_outputs/tables'));a=a.parse_args();a.output.mkdir(parents=True,exist_ok=True)
def save(n,rows):
 with (a.output/n).open('w',encoding='utf-8-sig',newline='') as f:csv.writer(f).writerows(rows)
r=pd.read_csv(a.supplement/'Economy_robustness_coefficients.csv')
def get(m):return r[(r.model==m)&(r.term=='fin17f')].iloc[0]
def fmt(z):return f'{z.b:.4f} ({z.se:.4f}); N={int(z.n)}'
save('Table_A10_A.csv',[['Sample / model','M1','M2','M3','M4'],['All-income; no regions']+[fmt(get(f'All income common-sample M{i}')) for i in range(1,5)],['LMIC; region FE']+[fmt(get(f'LMIC common-sample M{i}')) for i in range(1,5)]])
g=pd.read_csv(a.derived/'gelbach.csv')
blocks=[('Emergency resilience',g.term.eq('fin24aSD_ND')),('Accounts and digital payments',g.term.isin(['account_t_d','g20_any'])),('Government transfer/pension',g.term.eq('fin37_38')),('General saving',g.term.eq('save_any_t_d')),('Region indicators',g.term.str.startswith('region_')),('Income indicators',g.term.str.startswith('income_'))]
save('Table_A10_B.csv',[['Covariate block','Contribution: baseline minus full']]+[[n,f'{g.loc[s,"contribution_baseline_minus_full"].sum():.5f}'] for n,s in blocks]+[['Total',f'{g.contribution_baseline_minus_full.sum():.5f}']])
b=pd.read_csv(a.supplement/'Economy_bootstrap.csv');mm=pd.read_csv(a.supplement/'Economy_robust_MM.csv')
rows=[['Regional model','OLS β (SE); N','Omit flags β (SE); N','Precision WLS β (SE); N','Population WLS β (SE); N','MM β']]
for i in range(1,5):
 m=f'Regional M{i}';rows.append([f'M{i}',*[fmt(get(m+s)) for s in ['', ' omit flagged',' precision WLS',' adult population WLS']],f'{mm.loc[mm.model==m,"coefficient_saving"].iloc[0]:.4f}'])
save('Table_A11_A.csv',rows)
save('Table_A11_B.csv',[['Model','Bootstrap 95% CI','Leave-one-out range','Valid draws']]+[[z.model,f'[{z.lo:.4f}, {z.hi:.4f}]',f'{z.loo_min:.4f}–{z.loo_max:.4f}',int(z.valid_draws)] for z in b.itertuples()])
ame=pd.read_csv(a.supplement/'VN_adjusted_marginal_effects.csv')
disp={'S':'Old-age saving (0→1)','A':'Account (0→1)','female':'Female vs male','workforce':'In vs outside workforce','inc_q_2.0':'Income Q2 vs Q1','inc_q_3.0':'Income Q3 vs Q1','inc_q_4.0':'Income Q4 vs Q1','inc_q_5.0':'Income Q5 vs Q1','educ_2.0':'Secondary vs primary or less','educ_3.0':'Tertiary vs primary or less','age: average derivative per year':'Age: derivative per year'}
rows=[['Contrast','Top concern (N=998)','Old-age saving (N=998)','Top concern, ages 25–59 (N=665)']]
for term,lab in disp.items():
 row=[lab]
 for m in ['Viet Nam worry','Viet Nam saving','Viet Nam ages 25–59 worry']:
  z=ame[(ame.model==m)&(ame.contrast==term)]
  if z.empty:row.append('—')
  else:
   z=z.iloc[0];pv='<0.001' if z.p<.001 else f'{z.p:.3f}';row.append(f"{100*z.ame:.2f} [{100*z.lo:.2f}, {100*z.hi:.2f}]; p{' ' if z.p<.001 else '='}{pv}")
 rows.append(row)
save('Table_A12.csv',rows)
