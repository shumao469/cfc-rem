"""Export the two figure data tables from the project's frozen analysis summaries.
Run only inside the project.  The portable figure renderer uses the resulting CSVs.
"""
from pathlib import Path
import hashlib,json
import numpy as np
import pandas as pd
X=Path(__file__).resolve().parent
ROOT=X.parents[1]
V27=ROOT/'20261223_phase2_v27/results'
V30=ROOT/'20261223_phase2_v30/figures/source'
V41=ROOT/'20261225_phase2_v41'
hashes={}
def read(f):
    hashes[f.relative_to(ROOT).as_posix()]=hashlib.sha256(f.read_bytes()).hexdigest()
    return pd.read_csv(f)
def one(t,**q):
    for k,v in q.items():t=t.loc[t[k]==v]
    assert len(t)==1,(q,len(t))
    return t.iloc[0]
def add(out,panel,cohort,model,op,metric,row,source,units,unit,denom,group='all',interval=True):
    out.append(dict(panel=panel,cohort=cohort,group=group,model=model,setting=op,metric=metric,
                    mean=row['mean'],lo=row.lo if interval else np.nan,hi=row.hi if interval else np.nan,
                    units=units,unit=unit,measure=denom,source=source.relative_to(ROOT).as_posix()))
def save(name,rows):
    t=pd.DataFrame(rows)
    assert not t.duplicated(['panel','cohort','group','model','setting','metric']).any()
    t.to_csv(X/(name+'.csv'),index=False,encoding='utf8')
def close(x,y):
    np.testing.assert_allclose(x,y,atol=1.e-7,rtol=0)

don=V27/'donors.csv'
d=read(don).query('window=="full"')
ref=V41/'results/reference.csv'
e=read(ref).query("reference=='donor' and op=='native'")
models={'gru':'GRU','fine':'T45'}
rows=[]
for m,model in models.items():
    for metric in ['restored','new','lost','rescued','restored_pct','gain']:
        s=one(d,op='native',group='common',model=m,metric=metric)
        assert s.n==35 and s.events==789
        add(rows,'a,b' if m=='gru' else 'b','Original',model,'native',metric,s,don,35,'recording','%' if metric=='restored_pct' else 'pp')
    for metric,key in [('gain','G'),('net','N')]:
        for group,g in [('common','all'),('dli','DLI'),('other','non-DLI')]:
            if m=='fine' and g!='all':continue
            s=one(d,op='native',group=group,model=m,metric=metric)
            comp=one(e,cohort='orig',group={'common':'all','dli':'dli','other':'noDLI'}[group],model=m,metric=key)
            close(s['mean'],comp['mean'])
            add(rows,'c','Original',model,'native',key,s,don,int(s.n),'recording','pp',g)
        s=one(e,cohort='mssv',group='all',model=m,metric=key)
        assert s.units==87 and s.records==128
        add(rows,'c','MSSV',model,'native',key,s,ref,87,'archived subject ID','pp')
save('Fig4',rows)

rows=[]
thfile=V30/'5_threshold.csv'
t=read(thfile).query('group=="common"')
for m,model in models.items():
    for op in ['native','q99','q975','q95','q90','q80']:
        for key in ['hit','NN_as_R']:
            s=one(t,model=model,setting=op,metric=key)
            assert s.n==35
            add(rows,'a','Original',model,op,key,s,thfile,35,'recording','%')
    for op in ['native','q95']:
        for key in ['rescued','restored','restored_pct']:
            s=one(d,model=m,group='common',op=op,metric=key)
            add(rows,'c','Original',model,op,key,s,don,35,'recording','%' if key=='restored_pct' else 'pp')
diff=V30/'5_threshold_contrasts.csv'
orig=read(diff).query("model=='T45-GRU' and group=='common' and setting=='q95'")
extfile=V41/'calibration/summary.csv'
ext=read(extfile).query("model=='fine-minus-gru' and group=='all' and op=='local_q95'")
pairfile=V41/'results/paired_reference.csv'
pair=read(pairfile).query("cohort=='orig' and group=='all' and reference=='donor' and model=='fine-minus-gru' and op=='site_q95'")
stfile=V41/'results/paired_stage.csv'
st=read(stfile).query("cohort=='orig' and group=='all' and model=='fine-minus-gru' and op=='site_q95'")
for k,key in [('hit','NR_R'),('NN_as_R','NN_R'),('NW_as_R','NW_R')]:
    a=one(orig,metric=k)
    close(a['mean'],one(st,metric=key)['mean'])
    add(rows,'b','Original','T45-GRU','site_q95',key,a,diff,35,'recording','pp')
    b=one(ext,metric=key)
    add(rows,'b','MSSV','T45-GRU','local_q95',key,b,extfile,87,'archived subject ID','pp')
x=d.query("group=='common' and op=='q95'").pivot(index='model',columns='metric',values='mean')
delta=x.loc['fine']-x.loc['gru']
for k in ['P','G','D']:
    a=one(pair,metric=k)
    close(a['mean'],dict(P=delta.hit-delta.gain,G=delta.gain,D=delta.hit)[k])
    # D in panel d and REM entry in b are the same contrast; use the published series throughout.
    if k=='D':a=one(orig,metric='hit')
    add(rows,'d','Original','T45-GRU','site_q95',k,a,diff if k=='D' else pairfile,35,'recording','pp')
    b=one(ext,metric=k)
    add(rows,'d','MSSV','T45-GRU','local_q95',k,b,extfile,87,'archived subject ID','pp')
save('Fig5',rows)
(X/'upstream_hashes.json').write_text(json.dumps(hashes,indent=2)+'\n',encoding='utf8')
