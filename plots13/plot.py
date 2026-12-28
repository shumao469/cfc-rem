"""Reproduce Figures 1–3 from the accompanying source tables. No network or project paths required."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from pathlib import Path
import pandas as pd
import numpy as np
import json,hashlib
HERE=Path(__file__).resolve().parent
DATA=HERE/'data'
O=HERE/'artwork'
O.mkdir(exist_ok=True)
sources=json.loads((HERE/'sources.json').read_bytes())
mpl.rcParams.update({'svg.hashsalt':'sleep-replay-42'})
K='#15191d'; R='#00796c'; N='#33558a'; A='#b74814'; G='#54616a'; L='#d9e1e3'; M='#764187'; H='#eef4f6'
rc={'font.family':'Arial','font.size':8,'axes.titlesize':8.5,'axes.labelsize':8,'axes.linewidth':.6,'axes.spines.right':False,'axes.spines.top':False,'axes.labelpad':2,'axes.edgecolor':'black','xtick.major.size':2.6,'ytick.major.size':2.6,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.pad':2,'ytick.major.pad':2,'pdf.fonttype':42,'svg.fonttype':'none','path.simplify':False,'text.color':K}
mpl.rcParams.update(rc)
inputs={}
def read(path):
    key=path.relative_to(HERE).as_posix()
    inputs[key]=hashlib.sha256(path.read_bytes()).hexdigest()
    assert inputs[key]==sources[key]['sha256'],key
    return pd.read_csv(path)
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
    stem=O/f'Fig{k}'
    f.savefig(stem.with_suffix('.pdf'),dpi=600,facecolor='white',metadata={'CreationDate':None,'ModDate':None})
    f.savefig(stem.with_suffix('.svg'),dpi=600,facecolor='white',metadata={'Date':None})
    f.savefig(stem.with_suffix('.png'),dpi=600,facecolor='white')
    plt.close(f)
def note(x,y,items):
    for off,t,c,ls in items:
        line(x+off,y,x+off+14,y,c,1.25,ls)
        txt(x+off+18,y,t,c)
def zero(a):
    a.axvline(0,lw=.7,color=K,ls='--',zorder=-1)
def rect(x,y,w,h,c,ec='none',lw=.6,ls='-'):
    f.add_artist(Rectangle((x/515.52,1-(y+h)/(72*f.get_figheight())),w/515.52,h/(72*f.get_figheight()),color=None,facecolor=c,edgecolor=ec,lw=lw,ls=ls,transform=f.transFigure,zorder=0.25))
def center(x,y,s,c=K,b=False,size=8):
    txt(x,y,s,c,size,b,ha='center')
def read_bands():
    su=read(DATA/'bands/summary.csv').set_index(['window','contrast','metric']).sort_index()
    by=read(DATA/'bands/by_mouse.csv')
    cells={}
    for i,met in enumerate(['delta','theta','hf','emg']):
        for w,win in enumerate(['first4','middle4']):
            for j,con in enumerate(['NR-NN','NW-NN']):
                item=su.loc[(win,con,met)]
                obs=by[(by.window==win)&(by.contrast==con)]
                assert len(obs)==obs.rid.nunique()==item.n==11
                assert np.isclose(obs[met].mean(),item['mean'],atol=1.e-10)
                assert (obs.events_A.sum(),obs.events_B.sum())==((97 if j==0 else 30),609)
                v,l,h=item['mean'],item.lo,item.hi
                assert -8<l<=v<=h<10
                cells[i,w,j]=[v,v-l,h-v]
    return cells

def fig1():
    start(352)
    wave=read(DATA/'spectra/example_waveforms.csv')
    psd=read(DATA/'spectra/group_psd.csv')
    head(4,8,'(a)')
    txt(8,97,'Voltage (µV)',ha='center',rotation=90)
    rows=[('eeg1_uv','ECoG',290,200),('delta_uv','δ\n0.5–4 Hz',130,100),
          ('theta_uv','θ\n6–10 Hz',130,100),('hf_uv','HF\n30–45 Hz',130,100),('emg_uv','EMG',64,50)]
    stages=[('NN','Persistent NREM',N),('NR','REM entry',R),('NW','Awakening',A)]
    for j,(s,stage,c) in enumerate(stages):
        x0=82+j*145
        center(x0+67,8,stage,c,True)
        sig=wave.loc[wave.direction==s]
        assert len(sig)==1600 and set(sig.rid)=={'DLI11'} and np.allclose(sig.local_s,np.arange(1600)/400)
        for k,(feature,label,lim,yt) in enumerate(rows):
            a=ax(x0,18+34*k,134,29)
            assert sig[feature].abs().max()<lim
            a.axhline(0,lw=.43,color='#c4cdd2')
            a.plot(sig.local_s,sig[feature],color=K,lw=.41 if k in (0,4) else (.49 if k==3 else .62),solid_capstyle='round')
            a.set(xlim=(0,4),ylim=(-lim,lim),xticks=[0,1,2,3,4],yticks=[-yt,0,yt])
            if k!=4:
                a.spines['bottom'].set_visible(False)
                a.set_xticks([])
            if not j:center(36,32.5+k*34,label,K,k in (0,4))
            else:a.spines['left'].set_visible(False);a.set_yticks([])
            if (k,j)==(4,1):a.set_xlabel('Time from annotation (s)')
    line(4,212,511,212)
    head(4,223,'(b)')
    note(26,223,[(0,'NREM',N,'-'),(52,'REM',R,'--'),(98,'Wake',A,':')])
    a=ax(36,240,144,81)
    for startf,endf,name in [(.5,4,'δ'),(6,10,'θ'),(30,45,'HF')]:
        a.axvspan(startf,endf,facecolor='#e8edef',lw=0)
        a.text((startf+endf)/2,465,name,color=G,ha='center',va='center',fontsize=8)
    for (s,stage,c),ls in zip(stages,['-','--',':']):
        group=psd.loc[psd.direction==s]
        assert np.allclose(group.hz,np.arange(.5,45.01,.25)) and np.allclose(10**(group.mean_db/10),group.geomean_linear)
        assert group.geomean_linear.between(.55,370).all()
        a.plot(group.hz,group.geomean_linear,color=c,lw=1.04,ls=ls)
    a.set_yscale('log')
    a.set(xlim=(0,45.5),ylim=(.52,720),xticks=[0,10,20,30,40,45],xlabel='Frequency (Hz)',ylabel='ECoG PSD (µV²/Hz)')
    a.set_yticks([1,10,100],['1','10','100'])
    a.minorticks_off()
    head(198,223,'(c)')
    cells=read_bands()
    palette=[(R,R),('#a5d6cc',R),(A,A),('#f1bc9f',A)]
    legend=['REM 0–4 s','REM 14–18 s','Wake 0–4 s','Wake 14–18 s']
    labels=['δ (0.5–4 Hz)','θ (6–10 Hz)','HF (30–45 Hz)','EMG']
    a=ax(230,240,279,81)
    a.set_axisbelow(True)
    for k,((fc,ec),lab,x,offset) in enumerate(zip(palette,legend,[223,288,363,433],[-.265,-.10,.10,.265])):
        rect(x,220,8,6,fc,ec,.55);txt(x+12,223,lab)
        j,w=divmod(k,2)
        vals=np.array([cells[i,w,j] for i in range(4)])
        a.bar(np.arange(4)+offset,vals[:,0],width=.137,yerr=vals[:,1:].T,facecolor=fc,edgecolor=ec,linewidth=.55,zorder=3,
              error_kw=dict(elinewidth=.70,capsize=1.85,capthick=.7,ecolor=K))
    a.set(xlim=(-.5,3.5),ylim=(-8,10),yticks=[-8,-4,0,4,8],xticks=range(4),xticklabels=labels,ylabel='Band power vs. NREM (dB)')
    a.tick_params(axis='x',length=0,pad=5)
    a.axhline(0,color='#424b50',lw=.72,zorder=2)
    a.grid(axis='y',lw=.44,color=L)
    save(1)


def event_data():
    curves=[read(DATA/'curves'/f'{metric}.csv') for metric in ('roc','pr')]
    sc=read(DATA/'curves/summary.csv').set_index(['direction','model'])
    for dr,counts in [('NR',(39,805,1971)),('NW',(35,436,1890))]:
        assert np.all(sc.loc[dr][['n','positive','negative']].values==counts)
    for i,df in enumerate(curves):
        x,y,metric=[('fpr','tpr','auc'),('recall','precision','ap')][i]
        for idx,g in df.groupby(['direction','model']):
            g=g.sort_values('order')
            assert (np.diff(g[x])>=0).all() and np.isclose(np.trapezoid(g[y],g[x]),sc.loc[idx,metric],atol=1e-11)
    return curves,sc

styles={'Current LR':('#555b61',(0,(3.5,2))), 'GRU':(N,(0,(5,1.6,1,1.6))), 'T45':(R,'-'),
        'Mean LR':('#7d536a',(0,(1.6,1.4))), 'LSTM':('#c87027',(0,(3,1))), 'T6':('#584478','-')}
display=('Current LR','GRU','T45')
def event_plot(a,curves,sc,direction,i,models=display,small=True):
    x,y,metric,xlabel,ylabel=[('fpr','tpr','auc','False positive rate','True positive rate'),('recall','precision','ap','Recall','Precision')][i]
    ref=sc.loc[(direction,models[0]),'prevalence']
    if i==0:a.plot([0,1],[0,1],color='#929b9e',lw=.69,ls=':',zorder=0)
    else:a.axhline(ref,color='#929b9e',lw=.69,ls=':',zorder=0)
    for model in models:
        q=curves[i]
        q=q[(q.direction==direction)&(q.model==model)].sort_values('order')
        c,ls=styles[model]
        a.plot(q[x],q[y],color=c,ls=ls,lw=1.10 if small else 1.22,zorder=3)
    ticks=[0,.5,1] if small else [0,.25,.50,.75,1]
    labs=['0','0.5','1'] if small else ['0','0.25','0.50','0.75','1']
    a.set(xlim=(0,1.012),ylim=(0,1.014),xticks=ticks,yticks=ticks,xticklabels=labs,yticklabels=labs,xlabel=xlabel,ylabel=ylabel)
    a.grid(color='#e5eaec',lw=.43,zorder=-1)
    a.set_axisbelow(True)

def paired_graphs():
    curves,sc=event_data()
    for j,dr in enumerate(['NR','NW']):
        off=257*j
        head(4+off,232,('(d)  REM entry vs. persistent NREM','(e)  Awakening vs. persistent NREM')[j])
        txt(250+off,232,('39 recordings','35 recordings')[j],ha='right')
        for i in range(2):
            a=ax(34+off+125*i,246,89,82)
            event_plot(a,curves,sc,dr,i)
    for j,model in enumerate(display):
        col,ls=styles[model];x=[85,188,265][j]
        line(x,361,x+19,361,col,1.22,ls);txt(x+24,361,model,col)
    line(344,361,362,361,'#879097',.85,':')
    txt(367,361,'Reference')
    save(2)

def fig2():
    start(369)
    head(4,8,'(a)')
    head(231,8,'(b)  Recording-wide staging')
    for x,label in [(47,'26-s history'),(117,'4-s target'),(184,'Decoder')]:
        center(x,10,label,K,True)
    for i,model in enumerate(['Current LR','Mean LR','GRU, LSTM, T6','T45']):
        y=30+20*i
        left,right='#e4eaee','#f1f3f4'
        if i<2:
            rect(18,y-7,58,14,'#f4f5f6' if i==0 else left)
            center(47,y,'Unused' if i==0 else '6 means',G if i==0 else K)
            rect(88,y-7,58,14,right)
            center(117,y,'6 means')
            # Distinct input blocks. A plus sign could imply an elementwise sum.
        else:
            # One contiguous ordered sequence. Tint changes between the two epochs.
            rect(18,y-7,64,14,left)
            rect(82,y-7,64,14,right)
            center(82,y,('6 log powers per second','45 log powers per second')[i-2])
        line(148,y,155,y,K)
        line(152,y-2,155,y,K)
        line(152,y+2,155,y,K)
        txt(158,y,model)
    data=read(DATA/'metrics/summary.csv').set_index(['model','metric'])
    mods=['Current LR','Mean LR','GRU','LSTM','T6','T45']
    a=ax(264,23,244,66)
    for j,(m,c,label) in enumerate([('f1_N',N,'NREM'),('f1_R',R,'REM'),('f1_W',A,'Wake')]):
        rect(369+49*j,5,8,6,c);txt(380+49*j,8,label)
        q=data.xs(m,level='metric').loc[mods]
        assert (q.n==39).all()
        a.bar(np.arange(6)+.245*(j-1),q['mean'],width=.22,color=c,yerr=np.stack((q['mean']-q.lo,q.hi-q['mean'])),error_kw={'elinewidth':.7,'capsize':1.6,'capthick':.75,'ecolor':K})
    a.set(ylim=(0,1),yticks=[0,.25,.5,.75,1],ylabel='F1 score',xlim=(-.55,5.55),xticks=range(6),xticklabels=['Current\nLR','Mean\nLR']+mods[2:])
    a.tick_params(axis='x',length=0,pad=3)
    a.grid(axis='y',color=L,lw=.42);a.set_axisbelow(True)
    line(4,113,511,113)
    head(4,124,'(c)  Event-aligned staging')
    txt(511,124,'Predictions within each annotated stage (%)',ha='right')
    cm=read(DATA/'results/confusion.csv').query('group=="all"').set_index(['model','truth'])
    stages=['NREM','REM','Wake']
    cmap=LinearSegmentedColormap.from_list('slate',['#f7f9f9','#d0e0e7','#769fb5','#24536f','#102e42'])
    for i,(key,label) in enumerate([('current','Current LR'),('gru','GRU'),('fine','T45')]):
        x=57+170*i
        a=ax(x,145,110,49)
        assert (cm.loc[key].records==35).all()
        assert cm.loc[key].loc[stages,'events'].tolist()==[1890,789,436]
        ar=cm.loc[key].loc[stages,stages].to_numpy()
        assert np.allclose(ar.sum(axis=1),100)
        center(x+55,137,label,K,True)
        a.imshow(ar,vmin=0,vmax=100,cmap=cmap,aspect='auto',interpolation='nearest')
        for row,col in np.ndindex(3,3):
            a.text(col,row,f'{ar[row,col]:.1f}',va='center',ha='center',color='white' if ar[row,col]>=55 else K,weight='bold' if row==col else 'normal')
        a.set(xticks=range(3),yticks=range(3),xticklabels=stages,yticklabels=stages)
        for t in [.5,1.5]:
            a.axvline(t,lw=.75,color='white');a.axhline(t,lw=.75,color='white')
        if i==0:a.set_ylabel('Annotated',labelpad=4)
        a.tick_params(length=0,pad=3)
        for s in a.spines.values():s.set_visible(False)
    center(282,213,'Predicted stage')
    line(4,221,511,221)
    paired_graphs()

def fig3():
    start(296)
    head(4,8,'(a)')
    center(93,8,'History (26 s)')
    center(176,8,'Fixed (4 s)')
    xb=35+26/30*157
    for x1,x2,cc in [(35,xb-1,G),(xb+1,192,K)]:
        line(x1,16,x2,16,cc,.8)
        for x in [x1,x2]:line(x,16,x,20,cc,.8)
    sp=read(DATA/'example/example_spectrum.csv')
    assert np.array_equal(sp.second,np.arange(-26,4))
    assert np.array_equal(np.array(sp.columns[1:],dtype=int),np.arange(1,46))
    v=sp.iloc[:,1:].values
    a=ax(35,25,157,82)
    assert v.shape==(30,45) and (v<-10).sum()==54 and (v>10).sum()==26
    im=a.imshow(v.T,origin='lower',extent=[-26,4,.5,45.5],vmin=-10,vmax=10,aspect='auto',interpolation='nearest',cmap='RdBu_r')
    a.set(xlim=(-26,4),ylim=(0,45.5),xticks=[-26,-20,-15,-10,-5,0,4],yticks=[0,10,20,30,45],ylabel='Frequency (Hz)')
    a.axvline(0,color=K,lw=1,ls='--')
    a.set_xlabel('Time from annotation (s)')
    cb=f.colorbar(im,cax=ax(199,25,6,82),ticks=[-10,0,10],extend='both',extendfrac=.055)
    center(214,9,'Relative')
    center(214,18,'power (dB)')
    head(243,8,'(b)  1–3 Hz substitution')
    txt(508,8,'REM entry vs. persistent NREM',ha='right')
    au=read(DATA/'source/3_slow.csv').query("n==39").set_index(['arch','metric'])
    mods=['mean','gru','lstm','transformer','fine']
    a=ax(280,39,227,73)
    total=au.xs('delta',level='metric').loc[mods]
    check=np.zeros(5)
    for j,(key,col,x,lab) in enumerate([('viaT',R,243,'Theta/slow (T)'),('viaH',A,313,'HF fraction (F)'),('viaRest','#8797a4',396,'Other')]):
        q=au.xs(key,level='metric').loc[mods]
        check+=q['mean'].values
        a.bar(np.arange(5)+.195*(j-1.5),q['mean'],width=.17,color=col)
        rect(x,22,7,6,col);txt(x+10,25,lab)
    assert np.allclose(total['mean'],check,atol=1e-6)
    txt(443,25,'◆',K,7,fontfamily='DejaVu Sans')
    txt(454,25,'Total')
    a.errorbar(np.arange(5)+.195*1.5,total['mean'],yerr=np.stack((total['mean']-total.lo,total.hi-total['mean'])),fmt='D',color=K,ms=3.5,capsize=2,lw=.85)
    ticks=np.arange(-1,4)*.05
    a.set(xlim=(-.54,4.54),ylim=(-.055,.166),yticks=ticks,yticklabels=[f'{x:.2f}'.replace('-','−') for x in ticks],xticks=range(5),xticklabels=['Mean LR','GRU','LSTM','T6','T45'],ylabel='ΔAUC')
    a.tick_params(axis='x',length=0,pad=3)
    a.set_axisbelow(True);a.grid(axis='y',color=L,lw=.42);a.axhline(0,lw=.7,color=K)
    center(389,132,'ΔAUC = AUC(observed) − AUC(substituted)')
    line(4,143,511,143)
    head(4,157,'(c)')
    note(33,157,[(0,'Target, 15,540 s',K,'-'),(108,'Donor, 16,080 s',M,'--')])
    cu=read(DATA/'example/example_cues.csv')
    for i,key in enumerate(['high_pct','theta_slow_db']):
        a=ax(49,172+58*i,178,41)
        for nm,col,ls in [('Target',K,'-'),('Donor',M,'--')]:
            q=cu[cu.source==nm]
            assert np.array_equal(q.second,np.arange(-26,0))
            a.step(q.second.tolist()+[0],q[key].tolist()+[q[key].iloc[-1]],where='post',lw=1,color=col,ls=ls)
        a.set(xlim=(-26,0),xticks=[-26,-20,-15,-10,-5,0],ylim=((0,20) if not i else (-5,20)),yticks=([0,10,20] if not i else [-5,0,10,20]),ylabel=['HF fraction\nF (%)','Theta/slow\nT (dB)'][i])
        if not i:a.tick_params(labelbottom=False)
        else:a.axhline(0,lw=.55,ls=':',color=G,zorder=0)
        if i:a.set_xlabel('Time from each annotation (s)')
    head(243,157,'(d)  GRU decision')
    txt(510,157,'DLI05, fold A, seed 261223',ha='right')
    ex=read(DATA/'example/example_logits.csv')
    for x,lab in [(250,'ID'),(281,'F'),(323,'T'),(408,'REM − wake logit margin'),(493,'Call')]:
        txt(x,176,lab,b=True,ha='center')
    a=ax(353,183,89,85)
    a.set(xlim=(-5.2,5.2),ylim=(4.5,-.5),xticks=[-5,0,5],yticks=[])
    a.spines['left'].set_visible(False)
    zero(a)
    cols=['Wake','NREM','REM']
    assert ex.condition.tolist()==['Reference','High only','Ratio only','Joint','Additive']
    assert np.allclose(ex[cols].iloc[1]+ex[cols].iloc[2]-ex[cols].iloc[0],ex[cols].iloc[4],rtol=0,atol=1e-12)
    assert np.allclose(ex.REM-ex.Wake,ex.margin,rtol=1e-12,atol=1e-12)
    assert (ex[cols].idxmax(axis=1)==ex.call).all()
    assert ex.call.to_list()==['REM','REM','Wake','REM','Wake']
    ex['margin']=ex.REM-ex.Wake
    checks['Fig3d']=ex.round(8).to_dict('records')
    for k,(left,right) in enumerate([('Donor','Donor'),('Target','Donor'),('Donor','Target'),('Target','Target'),('','')]):
        y=183+17*(k+.5)
        txt(250,y,'ABCDP'[k],ha='center',b=True)
        if left:
            txt(281,y,left,M if left=='Donor' else K,ha='center')
            txt(323,y,right,M if right=='Donor' else K,ha='center')
        else:txt(302,y,'Additive',ha='center',b=True)
        v=ex.iloc[k]
        co=R if v.call=='REM' else A
        a.plot([0,v.margin],[k,k],color=co,lw=1.15)
        a.plot(v.margin,k,'o' if k<4 else 's',ms=4.7,mfc='white' if k==4 else co,mec=co)
        txt(461,y,f'{v.margin:+.2f}'.replace('-','−'),ha='center')
        txt(493,y,v.call,co,ha='center',b=True)
    line(243,251,511,251,G,.6,'--')
    txt(243,288,'P = B + C − A for each class logit before taking the margin.')
    save(3)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Please run without Python optimization.')
    checks={}
    fig1()
    fig2()
    fig3()
    assert set(inputs)==set(sources)
    checks['sources']=inputs
    checks['versions']={'matplotlib':mpl.__version__,'numpy':np.__version__,'pandas':pd.__version__}
    (O/'checks.json').write_text(json.dumps(checks,indent=2)+'\n',encoding='utf8')
    print('Rendered figures 1–3. All',len(inputs),'tables checked.')
