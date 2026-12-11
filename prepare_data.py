"""Rebuild analysis CSVs from original archive and R6 run register; no original files modified."""
import argparse, hashlib, io, zipfile
from pathlib import Path
import pandas as pd
import numpy as np

def prepare(archive, master, out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    expected='2b7814bc4affcd4446d07e9cea9868d0'
    assert hashlib.md5(Path(archive).read_bytes()).hexdigest()==expected, 'Archive checksum mismatch'
    r=pd.read_excel(master,sheet_name='Run index',header=4).dropna(subset=['run_id']).drop(columns=['Unnamed: 0'])
    tables=[]; audit=[]
    with zipfile.ZipFile(archive) as z:
        inventory=pd.read_excel(master,sheet_name='Source files',header=4).dropna(subset=['workbook'])
        for row in inventory.itertuples():
            assert hashlib.sha256(z.read(row.workbook)).hexdigest()==row.sha256,row.workbook
        for name, g in r.groupby('workbook',sort=False):
            with pd.ExcelFile(io.BytesIO(z.read(name))) as book:
                for a in g.itertuples():
                    if not a.available_n or pd.isna(a.first_row):continue
                    d=pd.read_excel(book,sheet_name=a.source_sheet,header=None).iloc[int(a.first_row)-1:int(a.last_row)]
                    tc,yc=(6,7) if a.medium=='Sodium' else (4,5)
                    t=pd.to_numeric(d.iloc[:,tc],errors='coerce'); y=pd.to_numeric(d.iloc[:,yc],errors='coerce')
                    ok=t.notna() & y.notna(); f=pd.DataFrame({'run_id':a.run_id,'source_row':d.index[ok]+1,'time_s':t[ok],'temperature_C':y[ok]})
                    assert len(f)==a.available_n,(a.run_id,len(f),a.available_n)
                    assert (np.diff(f.time_s)>0).all(),a.run_id
                    tables.append(f);audit.append({'run_id':a.run_id,'n':len(f),'workbook_sha256':hashlib.sha256(z.read(name)).hexdigest()})
    data=pd.concat(tables,ignore_index=True)
    for m in ['Air','Water','Sodium']:
        s=pd.read_excel(master,sheet_name=m+' samples',header=4).dropna(subset=['run_id'])
        j=s.merge(data,on=['run_id','source_row'],suffixes=('_master','_raw'),validate='one_to_one')
        assert len(j)==len(s) and np.allclose(j.time_s_master,j.time_s_raw,atol=1e-8) and np.allclose(j.temperature_C_master,j.temperature_C_raw,atol=1e-8),m
    # Release schema excludes filenames, DAQ timestamps and operational identifiers.
    data.to_csv(out/'samples.csv',index=False,float_format='%.9g')
    r[['run_id','medium','protocol','nominal_C','campaign','velocity_m_s','rpm','heating_s','available_n']].to_csv(out/'runs.csv',index=False)
    pd.read_excel(master,sheet_name='Published air',header=4).drop(columns=['Unnamed: 0']).to_csv(out/'published_air.csv',index=False)
    pd.DataFrame(audit).to_csv(out/'provenance.csv',index=False)
    print('Verified archive, workbook hashes and every master sample:',len(data),'points',data.run_id.nunique(),'runs')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('archive');p.add_argument('master');p.add_argument('--out',default='data');a=p.parse_args();prepare(a.archive,a.master,a.out)
