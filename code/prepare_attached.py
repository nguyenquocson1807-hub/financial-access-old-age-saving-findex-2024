"""Extract public WDI and ASPIRE user-provided archives, choose 2018–2024 (latest <=2024)."""
import argparse, zipfile, tempfile, pathlib, json, re, hashlib
import pandas as pd
ap=argparse.ArgumentParser();ap.add_argument('wdi_zip');ap.add_argument('aspire_zip');ap.add_argument('output');args=ap.parse_args()
out=pathlib.Path(args.output);out.mkdir(exist_ok=True,parents=True)
wdi_codes=['SP.POP.DPND.OL','SP.DYN.LE00.IN','NY.GDP.PCAP.PP.KD','NY.GDP.PCAP.PP.CD','SI.POV.GINI']
aspire_codes=['per_si_allsi.cov_pop_tot','per_si_cp.cov_pop_tot','per_sa_sp.cov_pop_tot']
with zipfile.ZipFile(args.wdi_zip) as z:
 name=next(n for n in z.namelist() if n.endswith('_Data.csv'));w=pd.read_csv(z.open(name))
 metaname=next(n for n in z.namelist() if n.endswith('Metadata.csv'));(out/'wdi_metadata.csv').write_bytes(z.read(metaname))
yearcols=[c for c in w.columns if re.match(r'^\d{4} \[YR',c)];w=w[w['Series Code'].isin(wdi_codes)].melt(id_vars=['Series Name','Series Code','Country Name','Country Code'],value_vars=yearcols,var_name='year',value_name='value')
w['year']=w.year.str[:4].astype(int);w['value']=pd.to_numeric(w.value,errors='coerce');w=w.rename(columns={'Series Code':'code','Country Code':'country','Series Name':'indicator','Country Name':'economy'})
with tempfile.TemporaryDirectory() as td:
 with zipfile.ZipFile(args.aspire_zip) as z:
  name=next(n for n in z.namelist() if n.endswith('.dta'))
  with z.open(name) as f,open(pathlib.Path(td)/'aspire.dta','wb') as o:
   import shutil;shutil.copyfileobj(f,o)
 a=pd.read_stata(pathlib.Path(td)/'aspire.dta',columns=['Country_Code','Countries','Year','Indicator_Code','val','indicator_name'],convert_categoricals=False)
a=a[a.Indicator_Code.isin(aspire_codes)].copy()
a=a.rename(columns={'Country_Code':'country','Countries':'economy','Year':'year','Indicator_Code':'code','val':'value','indicator_name':'indicator'})
a['year_raw']=a.year;a['year']=pd.to_numeric(a.year,errors='coerce');a['value']=pd.to_numeric(a.value,errors='coerce')
a.to_csv(out/'aspire_selected_all_years.csv',index=False);w.to_csv(out/'wdi_selected_all_years.csv',index=False)
x=pd.concat([w,a],ignore_index=True);x=x[x.year.between(2018,2024)&x.value.notna()].copy()
assert not x.duplicated(['code','country','year']).any(), 'resolve duplicate observations'
x['year']=x.year.astype(int)
x.to_csv(out/'eligible_context_long.csv',index=False)
latest=x.sort_values('year').drop_duplicates(['country','code'],keep='last')
latest.to_csv(out/'selected_context_latest.csv',index=False)
for code in wdi_codes+aspire_codes:
 z=x[x.code==code]
 entries=[{'countryiso3code':r.country,'date':str(r.year),'value':r.value} for r in z.itertuples()]
 json.dump([{'source':'User provided archives; eligible 2018–2024'},entries],open(out/(code+'.json'),'w'),ensure_ascii=False)
 print(code,'available economy/aggregate codes',latest[latest.code==code].country.nunique(),'years',z.year.min(),z.year.max())
with open(out/'source_hashes.txt','w') as f:
 for p in [args.wdi_zip,args.aspire_zip]:f.write(hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()+'  '+pathlib.Path(p).name+'\n')
