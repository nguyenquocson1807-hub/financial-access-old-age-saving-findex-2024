"""Compare regenerated numerical outputs with the published snapshots (no silent tolerances for printed cells)."""
import csv,sys
from pathlib import Path
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parents[1];D=Path(sys.argv[1]).resolve()
checks=[]
def tab(p):return list(csv.reader(p.open(encoding='utf-8-sig',newline='')))
def check(a,b,mode='numeric'):
 if mode=='text':assert tab(a)==tab(b),f'Printed table mismatch: {b.name}'
 else:pd.testing.assert_frame_equal(pd.read_csv(a),pd.read_csv(b),check_exact=False,rtol=1e-8,atol=1e-10,check_dtype=False)
 checks.append((b.relative_to(ROOT).as_posix(),'PASS'))
for p in (D/'paper_outputs/tables').glob('*.csv'):
 b=ROOT/'tables'/('appendix' if p.name.startswith('Table_A') else 'main')/p.name;check(p,b,'text')
for p in (D/'paper_outputs/figures').glob('*.csv'):check(p,ROOT/'figures'/p.name)
for p in (D/'paper_outputs/supplement').glob('*.csv'):check(p,ROOT/'tables/supplement'/p.name)
for p in (D/'results').glob('*.csv'):
 b=ROOT/'data/derived'/p.name
 if b.exists() and not p.name.startswith(('corr_','desc_')):check(p,b)
for p in (D/'Vietnam').glob('*.csv'):check(p,ROOT/'data/derived'/p.name)
for p in (D/'sample_build').glob('*.csv'):check(p,ROOT/'data/samples'/p.name)
for p in (D/'table_build').glob('*.csv'):
 if p.name.startswith(('desc_','corr_','identities')):check(p,ROOT/'data/derived'/p.name)
assert len(list((D/'paper_outputs/tables').glob('*.csv')))==36
pd.DataFrame(checks,columns=['file','status']).to_csv(D/'reproduction_checks.csv',index=False)
print(f'{len(checks)} published tables/data files reproduced successfully.')
