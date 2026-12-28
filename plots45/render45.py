"""Portable generator for Figures 4 and 5. Run python -B render45.py.
Uses two frozen data tables from this directory. Each page is sized for both IEEE columns.
"""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.font_manager import fontManager
from pathlib import Path
import pandas as pd
import numpy as np
import shutil
O=Path(__file__).resolve().parent
F=O.parent/'figures'
F.mkdir(exist_ok=True)
K='#15191d'; R='#00796c'; N='#33558a'; A='#b74814'; G='#54616a'; L='#d9e1e3'; M='#764187'; H='#eef4f6'
rc={'font.family':'Arial','font.size':8,'axes.titlesize':8.5,'axes.labelsize':8,'axes.linewidth':.6,'axes.spines.right':False,'axes.spines.top':False,'axes.labelpad':2,'axes.edgecolor':'black','xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.pad':2,'ytick.major.pad':2,'pdf.fonttype':42,'svg.fonttype':'none','path.simplify':False,'text.color':K}
mpl.rcParams.update(rc)
mpl.rcParams['svg.hashsalt']='REM controlled replay, Figure 4–5'
if not any(t.name=='Arial' for t in fontManager.ttflist):
    mpl.rcParams['font.family']='Liberation Sans' if any(t.name=='Liberation Sans' for t in fontManager.ttflist) else 'DejaVu Sans'
def start(h):
    global f
    f=plt.figure(figsize=(7.16,h/72))
def ax(x,y,w,h):
    tot=f.get_figheight()*72
    return f.add_axes([x/515.52,1-(y+h)/tot,w/515.52,h/tot])
def txt(x,y,s,c=K,size=8,b=False,ha='left',**kw):
    f.text(x/515.52,1-y/(f.get_figheight()*72),s,ha=ha,va='center',color=c,fontsize=size,weight='bold' if b else 'normal',**kw)
def head(x,y,s):
    txt(x,y,s,b=True,size=9)
def line(x1,y1,x2,y2,c=L,w=.6,ls='-'):
    f.add_artist(Line2D(np.array([x1,x2])/515.52,1-np.array([y1,y2])/(f.get_figheight()*72),transform=f.transFigure,color=c,lw=w,ls=ls))
def save(k):
    for ext,dpi in [('pdf',600),('svg',600),('png',600),('proof.png',126)]:
        meta={'pdf':{'CreationDate':None},'svg':{'Date':None}}.get(ext)
        f.savefig(O/f'Fig{k}.{ext}',dpi=dpi,facecolor='white',metadata=meta)
    shutil.copyfile(O/f'Fig{k}.pdf',F/f'Fig{k}.pdf')
    plt.close(f)
def note(x,y,items):
    for off,t,c,ls in items:
        line(x+off,y,x+off+14,y,c,1.25,ls)
        txt(x+off+18,y,t,c)
def err(a,x,l,h,y,c=N,m='o',fc=None):
    assert a.get_xlim()[0]<=l<=x<=h<=a.get_xlim()[1],(a.get_xlim(),l,x,h)
    a.plot([l,h],[y,y],'-',color=c,lw=1.05)
    a.plot(x,y,m,ms=4.6,mfc=fc or c,mec=c,mew=.85)
def zero(a):
    a.axvline(0,lw=.7,color=K,ls='--',zorder=-1)
def rect(x,y,w,h,c,ec='none',lw=.6,ls='-'):
    f.add_artist(Rectangle((x/515.52,1-(y+h)/(72*f.get_figheight())),w/515.52,h/(72*f.get_figheight()),color=None,facecolor=c,edgecolor=ec,lw=lw,ls=ls,transform=f.transFigure,zorder=0.25))
def center(x,y,s,c=K,b=False,size=8):
    txt(x,y,s,c,size,b,ha='center')
def fig4():
    C='#145b74'; G='#57626a'; K='#1a2024'; E='#a54f23'; W='#ffffff'; gray='#c0c9cd'; light='#e7edef'
    data=pd.read_csv(O/'Fig4.csv')
    source=data.loc[data.panel!='c']
    agg=data.loc[data.panel=='c'].set_index(['cohort','group','model','metric'])
    z=source.pivot(index='model',columns='metric',values='mean')
    for _,m in z.iterrows():
        assert np.isclose(m.restored+m.new,m.rescued)
        assert np.isclose(m.rescued-m.lost,m.gain)
        assert np.isclose(100*m.restored/m.rescued,m.restored_pct)
    assert set(z.index)=={'GRU','T45'}
    d=z.loc['GRU']
    start(257)
    head(4,8,'(a)  REM detection by GRU')
    head(256,8,'(b)  Changes relative to the additive prediction (pp)')
    for x,t in zip([25,74,121,170,225],['Donor A','Additive P','Joint D','Outcome','Change (pp)']):
        center(x,28,t,b=True)
    line(3,36,246,36,gray)
    rows=[['Hit','Miss','Hit','Restored',d.restored],['Miss','Miss','Hit','New',d.new],['Either','Hit','Miss','Lost',-d.lost]]
    for i,row in enumerate(rows):
        y=49+20*i
        for j,x in enumerate([25,74,121]):
            rect(x-19,y-7,38,14,C if row[j]=='Hit' else ('#f5f6f7' if row[j]=='Either' else '#e8edf0'))
            center(x,y,row[j],W if row[j]=='Hit' else G)
        txt(150,y,row[3])
        txt(239,y,f'{row[4]:+.2f}'.replace('-','−'),E if i==2 else K,b=True,ha='right')
    line(3,102,246,102,gray)
    txt(4,114,'Gain over additivity',b=True)
    txt(239,114,f'{d.rescued:.2f} − {d.lost:.2f} = {d.gain:.2f} pp',C,b=True,ha='right')
    newcol='#b3d2de'
    x0=330;scale=30
    def x(v):return x0+scale*v
    center((x(0)+x(d.rescued))/2,24,f'Positive switches, {d.rescued:.2f} pp',C,True)
    line(x(0),32,x(d.rescued),32,C,.65)
    for u in [0,d.rescued]:line(x(u),32,x(u),37,C,.65)
    for i,(model,name)in enumerate([('GRU','GRU'),('T45','T45')]):
        r=z.loc[model]
        y=49+i*25
        txt(282,y,name,b=True,ha='right')
        rect(x(-r.lost),y-9,scale*r.lost,18,E)
        rect(x0,y-9,scale*r.restored,18,C)
        rect(x(r.restored),y-9,scale*r.new,18,newcol)
        if not i:
            center(x(r.restored/2),y,f'{r.restored_pct:.1f}% restored',W,True)
            center(x(r.restored+r.new/2),y,f'{100-r.restored_pct:.1f}%',K,True)
        center(494,y,f'{r.gain:+.2f}',K,True)
    center(494,32,'Gain G',b=True)
    line(x0,37,x0,88,K,.65)
    line(x(-1.55),88,x(5),88,K,.55)
    for u in range(-1,6):
        line(x(u),88,x(u),91,K,.55)
        center(x(u),97,str(u).replace('-','−'))
    for x1,label,c in [(282,'Lost',E),(335,'Restored',C),(411,'New',newcol)]:
        rect(x1,111,8,6,c);txt(x1+12,114,label)
    line(3,126,512,126,gray)
    head(4,139,'(c)')
    center(57,139,'Model, sample (n)',K,True)
    keys=[('Original','all','GRU'),('Original','all','T45'),('Original','DLI','GRU'),('Original','non-DLI','GRU'),('MSSV','all','GRU'),('MSSV','all','T45')]
    top=148.5; h=76.5
    for left,key,lab,cc,mark in [(96,'G','G = joint − additive',C,'o'),(311,'N','N = joint − donor',K,'s')]:
        a=ax(left,top,95,h)
        center(left+47.5,139,lab,cc,True)
        center(left+139,139,'Estimate [95% CI]',K,True)
        a.set_xlabel('Recall difference (pp)',labelpad=2.2)
        a.set(xlim=(-6,16),xticks=[-5,0,5,10,15],ylim=(5.5,-.5),yticks=[])
        a.spines['left'].set_visible(False)
        zero(a)
        for i,(co,sub,m) in enumerate(keys):
            u=agg.loc[(co,sub,m,key)]
            if i<2 and key=='G':assert np.isclose(z.loc[m,'gain'],u['mean'])
            y=top+h*(i+.5)/len(keys)
            lab=co if sub=='all' else sub
            if key=='G':txt(4,y,f'{m}, {lab} ({u.units:d})')
            err(a,u['mean'],u.lo,u.hi,i,cc,mark)
            txt(left+103,y,f"{u['mean']:+.2f}  [{u.lo:.2f}, {u.hi:.2f}]".replace('-','−'))
    for y in [top+h/3,top+2*h/3]:line(3,y,511,y,'#d1dade',.52)
    save(4)

def fig5():
    data=pd.read_csv(O/'Fig5.csv')
    start(210)
    head(4,8,'(a)  Original cohort')
    note(111,8,[(0,'GRU',N,'-'),(65,'T45',R,'--')])
    th=data.query("panel=='a'")
    a=ax(37,19,189,68)
    a.set(xlim=(0,30),ylim=(0,100),xticks=range(0,31,5),yticks=range(0,101,25),xlabel='Persistent NREM called REM (%)',ylabel='REM entry recall (%)')
    a.grid(axis='y',lw=.45,color=L)
    for model,c,mk in [('GRU',N,'o'),('T45',R,'s')]:
        s=th.loc[th.model==model].pivot(index='setting',columns='metric',values='mean')
        x,y=s.NN_as_R,s.hit
        seq=['q99','q975','q95','q90','q80']
        a.plot(x[seq],y[seq],color=c,lw=1.1,ls='-' if model=='GRU' else '--',marker=mk,ms=3,mec=c)
        a.plot(x.native,y.native,mk,mfc='white',ms=5.4,mec=c,mew=1.2)
        a.plot(x.q95,y.q95,mk,color=c,ms=5.2)
        for pt,offset in [('native',(6,-3) if model=='GRU' else (6,-7)),('q95',(4,-11) if model=='GRU' else (-14,9)),
                          ('q99',(-4,-12) if model=='GRU' else (-8,20)),('q80',(-10,-12) if model=='GRU' else (6,1))]:
            a.annotate(('Native' if pt=='native' else pt.upper()),(x[pt],y[pt]),textcoords='offset points',xytext=offset,color=c,arrowprops=dict(arrowstyle='-',lw=.65,color=c,shrinkB=3) if pt=='q99' and model=='T45' else None,ha='left')
    head(4,120,'(c)  Restored hits among positive switches')
    amt=data.loc[data.panel=='c'].pivot(index=['model','setting'],columns='metric',values='mean')
    rest=data.loc[(data.panel=='c')&(data.metric=='restored_pct')].set_index(['model','setting'])
    center(99,133,'Positive (pp)',K,True)
    center(214,133,'Share',K,True)
    a=ax(128,139,64,44)
    a.set(xlim=(0,100),xticks=[0,50,100],yticks=[],ylim=(3.5,-.5),xlabel='Restored share (%)')
    a.spines['left'].set_visible(False)
    for frac in [0,50,100]:a.axvline(frac,lw=.48,color=L,zorder=0)
    line(4,161,232,161,L,.45)
    for i,(m,c,mk) in enumerate([('GRU',N,'o'),('T45',R,'s')]):
        for j,op in enumerate(['native','q95']):
            row=rest.loc[(m,op)]
            y=2*i+j
            q=amt.loc[(m,op)]
            assert np.isclose(100*q.restored/q.rescued,row['mean'])
            err(a,row['mean'],row.lo,row.hi,y,c,mk,c if j else 'white')
            yy=139+(y+.5)*11
            if not j:txt(6,yy+5.5,m,c,b=True)
            txt(38,yy,'Q95' if j else 'Native',K)
            center(99,yy,f"{q.rescued:.2f}")
            center(214,yy,f"{row['mean']:.1f}%")
    right=data.query("panel in ['b','d']").set_index(['cohort','metric'])
    for co in ['Original','MSSV']:
        t=right.loc[co]['mean']
        assert abs(t.P+t.G-t.D)<1e-7 and abs(t.D-t.NR_R)<1e-7
    cols=[('Original',K,'o',449),('MSSV',M,'s',493)]
    for label,title,top,h,labels in [('b','REM call rates at Q95',22,65,[('NR_R','REM entry'),('NN_R','Persistent NREM'),('NW_R','Awakening')]),
                                      ('d','REM recall decomposition at Q95',132,51,[('P','Additive P'),('G','Gain G'),('D','Joint D')])]:
        ty=8 if label=='b' else 120
        head(249,ty,'('+label+')  '+title)
        a=ax(318,top,106,h)
        a.set(xlim=(-8,22),ylim=(2.5,-.5),xticks=[-5,0,5,10,15,20],xlabel='T45 minus GRU (pp)')
        a.set_yticks(range(3),[t[1] for t in labels])
        a.tick_params(axis='y',length=0,pad=5)
        zero(a)
        for j,(co,c,mk,xx) in enumerate(cols):
            f.add_artist(Line2D([(xx-16)/515.52],[1-ty/210],marker=mk,mfc=c if not j else 'white',mec=c,mew=.95,ms=4.1,color=c,ls='none',transform=f.transFigure))
            txt(xx-11,ty,co,c,b=True)
            for i,(key,lab) in enumerate(labels):
                q=right.loc[(co,key)]
                err(a,q['mean'],q.lo,q.hi,i+(-.205 if not j else .205),c,mk,'white' if j else c)
                txt(xx+15,top+h*(i+.5)/3,f"{q['mean']:+.2f}".replace('-','−'),c,ha='right')
    save(5)
if __name__=='__main__':
    fig4()
    fig5()
