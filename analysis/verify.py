"""Audit three-stage decision tables and calibration comparisons. Requires numpy, pandas and Python 3.11+."""
from pathlib import Path
import pandas as pd, numpy as np, json, hashlib
X=Path(__file__).resolve().parent
def read(n):return pd.read_csv(X/(n+'.csv'))
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def row(d,**kw):
    for k,v in kw.items():d=d[d[k]==v]
    assert len(d)==1,kw
    return d.iloc[0]
def near(x,y):np.testing.assert_allclose(x,y,rtol=0,atol=2e-7)
r=read('results/reference')
a=read('results/APD')
c=read('calibration/summary')
b=read('budget/local_budget_comparison')
v=read('budget/whole_summary')
mat={}
keys=['cohort','model','op','reference','group']
index=r.set_index(keys+['metric']).sort_index()
for k,d in a.groupby(keys):
    assert len(d)==27
    cells=np.zeros((3,3,3))
    for x in d.itertuples():
        cells[tuple('WNR'.index(i) for i in (x.Aclass,x.Pclass,x.Dclass))]=x.pct
    q=index.loc[k]
    z=q['mean']
    near(cells.sum(),100)
    p=cells.sum(0)
    near([cells[2].sum(),p[2].sum(),p[:,2].sum(),cells[2,:2,2].sum(),cells[:2,:2,2].sum(),p[2,:2].sum()],z[['A','P','D','restored','new','lost']])
    near([z.D-z.P,z.restored+z.new-z.lost,z.viaW+z.viaN,z.D-z.A,z.A-z.P],[z.G,z.G,z.G,z.N,z.gap])
    if z.pos>0: near(z.restored/z.pos*100,z.restored_pct)
    sel=['A','P','D','G','N','gap','restored','new','lost','restored_pct','viaW','viaN']
    mat['|'.join(k)]={'u':int(q.units.iloc[0]),'n':int(q.records.iloc[0]),'cube':cells.round(8).tolist(),
       **{m:[round(float(h),7) if pd.notna(h) else None for h in q.loc[m,['mean','lo','hi']]] for m in sel}}
assert len(mat)==228
t=read('calibration/site_effects')
near(t.NR_R,t.G+t.P)
for met in ('P','G','NR_R','NN_R','NW_R'):
    near(row(b,group='all',model='fine-minus-gru',metric=met)['mean'],row(t,comparison='t45_vs_gru',group='all')[met])
reg=read('external/records')
d=reg.query('eligible==1')
assert (len(reg),reg.animal.nunique(),len(d),d.animal.nunique(),d.NR.sum(),d.NW.sum(),d.NN.sum(),d.pairs.sum())==(148,92,128,87,3012,1207,7499,115110)
assert sum(row(c,model='gru',op='native',metric='NR_R',group='lab_'+str(j)).units for j in range(1,6))==87
assert row(read('calibration/split_reversals'),group='all').reverse_count==1000
assert row(read('calibration/site_split_effects'),group='all',comparison='t45_change').NR_gain_and_NN_nonhigher==964

# The two contrasts are paired estimates calculated before rounding.
for name,table,op in [('Original',read('results/paired_reference').query("cohort=='orig' and reference=='donor'"),'site_q95'),
                      ('MSSV',c,'local_q95')]:
    q=table[(table['group']=='all') & (table.op==op) & (table.model=='fine-minus-gru')].set_index('metric')['mean']
    near(q.P+q.G,q.D)
    assert q.G<0<q.D
    print(f'{name}, T45 minus GRU, local Q95 (pp)    P {q.P:+.4f}    G {q.G:+.4f}    D {q.D:+.4f}')
h=read('support/records')
for model in ('GRU','T45'):
    fixed=None
    for setting,pairs in [('on95_all',19194),('on95_99',8601),('on95_95',3734)]:
        keep=h[(h.model==model)&(h.setting==setting)].set_index('rid').sort_index()
        assert (len(keep),keep.targets.sum(),keep.pairs.sum())==(35,567,pairs)
        if fixed is None: fixed=keep
        assert fixed.index.equals(keep.index)
        near(keep[['targets','D']],fixed[['targets','D']])
roles=read('calibration/split_roles')
assert roles.split.nunique()==1000
for _,z in roles.groupby('split'):
    f=set(' '.join(z.calibration).split())
    g=set(' '.join(z.test).split())
    assert len(z)==5 and (len(f),len(g))==(29,58) and f.isdisjoint(g)
    assert f.union(g)==set(d.animal)
rates=read('calibration/split_rates').query("group=='all'")
z=rates.filter(regex='^fine-minus-gru_local_q95')
assert len(z)==1000 and (z.iloc[:,0]>0).all()
assert ((z.iloc[:,1]<=0)&(z.iloc[:,2]<=0)).sum()==572
assert (rates['fine-minus-gru_native_NR_R']<0).all()
print('Passed all 228 three-stage tables, the fixed-target comparisons, cohort totals and 1,000 calibration splits.')
