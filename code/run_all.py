"""One-command full reproduction; original restricted-access Findex microdata must be obtained separately.
All results are written to a new working directory, never over the repository snapshots.
"""
import argparse,hashlib,subprocess,sys,shutil,csv
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
ap=argparse.ArgumentParser()
ap.add_argument('--microdata',required=True,type=Path)
ap.add_argument('--aggregate',required=True,type=Path)
ap.add_argument('--wdi',type=Path);ap.add_argument('--aspire',type=Path)
ap.add_argument('--output',type=Path,default=Path('reproduction_run'))
ap.add_argument('--allow-source-version-difference',action='store_true',help='Allow nonmatching source SHA; numerical verification may fail.')
a=ap.parse_args()
if bool(a.wdi)!=bool(a.aspire):ap.error('Provide both WDI and ASPIRE source archives, or neither.')
src=list(csv.DictReader((ROOT/'data/dictionaries/source_files.csv').open()))
for i,p in enumerate([a.microdata,a.aggregate,a.wdi,a.aspire]):
 if p is None:continue
 if not p.is_file():ap.error(f'File not found: {p}')
 h=hashlib.sha256(p.read_bytes()).hexdigest()
 if h!=src[i]['sha256']:
  if not a.allow_source_version_difference:ap.error(f'Source SHA-256 differs for {src[i]["dataset"]}. Obtain the archived version, or explicitly allow a version difference.')
  print('WARNING: source version differs:',src[i]['dataset'],flush=True)
out=a.output.resolve();out.mkdir(parents=True,exist_ok=False)
inp=out/'inputs';shutil.copytree(ROOT/'data/context',inp)
shutil.copy2(a.microdata,inp/'microdata.dta');shutil.copy2(a.aggregate,inp/'aggregate.csv')
shutil.copy2(ROOT/'data/dictionaries/Findex_variables.csv',out/'table1_definitions.csv')
def run(file,*args):
 print('Running',file,flush=True);subprocess.run([sys.executable,str(ROOT/'code'/file),*map(str,args)],cwd=out,check=True)
if a.wdi:run('prepare_attached.py',a.wdi.resolve(),a.aspire.resolve(),'inputs')
run('estimate_core.py','inputs','results');run('estimate_diagnostics.py','inputs','results')
run('estimate_context.py','inputs','results');run('estimate_table_panels.py')
run('estimate_vietnam_age.py','inputs');run('verify_vn.py');run('audit_sample_and_region.py');run('build_exhibits.py');run('extended_checks.py')
run('build_revision_appendix.py');run('estimate_ilo.py','inputs','results','paper_outputs/tables');run('verify_reproduction.py',str(out))
print('Complete. Generated paper tables, figure images/data, and supplementary estimates:',out/'paper_outputs')
