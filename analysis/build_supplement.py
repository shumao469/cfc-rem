"""Build V42 Supplement sections S17-S20 from V41 aggregate data."""
from pathlib import Path
import pandas as pd, numpy as np
import subprocess,sys,hashlib,re
X=Path(__file__).resolve().parent
D=X
def load(path):return pd.read_csv(D/(path+'.csv'))
o=[]
def w(x=''):o.append(x.strip()+'\n')
def f(x,n=2):
    if pd.isnull(x):return '---'
    z=f'{x:.{n}f}'
    if float(z)==0:z=z.lstrip('-')
    return '$'+z+'$'
def ci(d,n=2):return f(d['mean'],n)+' ['+f(d.lo,n)+', '+f(d.hi,n)+']'
def head(n,txt,cols,labels,space=1.12,up=None):
    w(r'\par\smallskip\noindent\textbf{Table S'+str(n)+'. '+txt+r'.}\par')
    w(r'{\small\setlength{\tabcolsep}{2pt}\renewcommand{\arraystretch}{'+str(space)+'}\n'+r'\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}'+cols+r'@{}}'+'\n'+r'\toprule')
    if up:w(up)
    w(labels+r'\\'+'\n'+r'\midrule')
def row(*xs):w(' & '.join(str(x) for x in xs)+r'\\')
def mid():w(r'\midrule')
def end(note=None):
    w(r'\bottomrule'+'\n'+r'\end{tabular*}\par}')
    if note:w(r'{\small '+note+r'\par}')
def df(d,**keys):
    for k,v in keys.items():d=d[d[k]==v]
    assert not d.metric.duplicated().any() and len(d)
    return d.set_index('metric')
def vals(d,keys,n=2):
    return [f(d.loc[k,'mean'],n) for k in keys.split()]
mname={'gru':'GRU','fine':'T45','extra':'GRU-2400'}
names={'orig':'Original','mssv':'MSSV'}
labs=['lab_'+str(i) for i in range(1,6)]
r=load("results/reference")
def ref(co,m,group='all',target='donor',op='native'):
    return df(r,cohort=co,model=m,group=group,reference=target,op=op)
w(r"""
\clearpage
\section*{S17. External replay and the competing sleep stage}
\subsection*{Sampling and fixed models}
We used the Mouse Sleep Staging Validation dataset (MSSV, Rose et al., \href{https://doi.org/10.18112/openneuro.ds006366.v1.0.1}{OpenNeuro ds006366, version 1.0.1}). The release contains 148 recordings from five laboratories under 92 public subject identifiers (IDs). We grouped repeated sessions by ID. Each recording supplied EEG1 at 128 Hz and the released 4-s annotations. The channel name was common to the laboratories, although the electrode configurations could differ.

We had examined MSSV signals and annotations in earlier work. Before generating these replay outputs, we fixed the two sets of 18 Oxford-trained models, preprocessing, event rules, contrasts and original decision thresholds. We also specified an alternative threshold using only the original evaluation data (Section S19). We kept all five laboratories, including laboratory 3, where earlier checks indicated attenuation at high frequencies. The within-laboratory calibration, rearrangement checks and longer training were subsequent analyses.

We applied the scaling in Section S2 separately to each full recording. Artifact labels interrupted bouts. We kept the final 3-s annotation at its stated duration. Eligibility began at 632 s. We required 64 s of NREM before the boundary and 32 s of the indicated stage afterward. Persistent NREM controls followed the spacing and cap in Section S1. For the event comparisons we required at least two REM entries (NR), one awakening (NW) and one persistent NREM control (NN) in the same recording.
""")
ext=load("external/records")
head(18,"MSSV coverage and eligible events by laboratory","lrrrrrrrr",r"Lab & All IDs & All runs & IDs & Runs & NR & NW & NN & REM pairs")
for lab in labs+['all']:
    if lab=='all':mid()
    a=ext if lab=='all' else ext[ext.lab==lab]
    d=a[a.eligible==1]
    row('Total' if lab=='all' else lab[-1],a.animal.nunique(),len(a),d.animal.nunique(),len(d),*[f'{i:,}' for i in d[['NR','NW','NN','pairs']].sum()])
end('The final six columns describe the event sample. Each recording with $k$ REM entries contributed $k(k-1)$ ordered target--donor pairs. Section S20 uses all runs for recording-wide scores.')
w(r"""
\subsection*{Contributions by source}
For each competitor, we subtracted the percentage of REM calls lost to that stage from the percentage gained from it when moving from the additive prediction $P$ to the observed decision $D$. The two net contributions sum to $G$. Table S19 uses another REM entry from the same recording as the reference $A$ and the original thresholds.
""")
head(19,r"Recall at REM entry (\%), gain over additivity and net change from reference (pp)","lrrrrrrrrr",r"Source & Units & Recall & Wake & NREM & $G$ & $N$ & Recall & $G$ & $N$",1.11,r'& & \multicolumn{5}{c}{GRU} & \multicolumn{3}{c}{T45}\\'+'\n'+r'\cmidrule(lr){3-7}\cmidrule(lr){8-10}')
for co,sites in [('orig',['oxford','dli','kist','berkeley','all']),('mssv',labs+['all'])]:
    if co=='mssv':mid()
    for site in sites:
        label=names[co] if site=='all' else ('Lab '+site[-1] if co=='mssv' else {'oxford':'Oxford','dli':'DLI','kist':'KIST','berkeley':'Berkeley'}[site])
        a=ref(co,'gru',site)
        row(label,int(a.loc['D','units']),*vals(a,'D'),*vals(a,'viaW viaN',3),*vals(a,'G N'),*vals(ref(co,'fine',site),'D G N'))
end()
w(r"""
We averaged fits and events or eligible pairs within each recording. Units received equal weight. Each original unit was a recording. For MSSV, we averaged recordings within an ID first. Unless stated otherwise, brackets in Sections S17--S20 give descriptive 95\% percentile intervals from 20,000 paired resamples of units with fits and thresholds fixed. These intervals describe variation among the sampled units within the observed laboratory mix.
""")
w(r"""
\clearpage
\subsection*{Following the same REM entry across three decisions}
Table S20 follows each annotated REM entry from $P$ to $D$. For each competitor, an entry that changes to REM restores a detection if $A$ also classified that entry as REM. Otherwise it adds a new detection. The denominator includes all weighted comparisons, including those where $P$ and $D$ agree. A cell therefore measures the frequency of a particular pair of decisions across the full sample.
""")
head(20,r"Decisions under $P$ and $D$ at annotated REM entries (\%)","lllrrrrrr",r"Data & Decoder & $P$ & Wake & NREM & REM & Restored & New & Lost",1.15,r'& & & \multicolumn{3}{c}{Decision under $D$} & \multicolumn{3}{c}{Switches involving REM}\\'+'\n'+r'\cmidrule(lr){4-6}\cmidrule(lr){7-9}')
cubes=load("results/APD").query('group=="all" and reference=="donor" and op=="native"')
for co in names:
    for m in ('gru','fine'):
        if (co,m)!=('orig','gru'):mid()
        cube=np.zeros((3,3,3))
        for x in cubes[(cubes.model==m)&(cubes.cohort==co)].itertuples():
            cube[tuple('WNR'.index(y) for y in (x.Aclass,x.Pclass,x.Dclass))]=x.pct
        c=cube.sum(0)
        assert abs(c.sum()-100)<1e-6 and np.isclose(cube[2,:2,2].sum(),ref(co,m).loc['restored','mean'])
        for i,label in enumerate(['Wake','NREM','REM']):
            switch=[f(cube[2,i,2],3),f(cube[:2,i,2].sum(),3),'---'] if i<2 else ['---','---',f(c[2,:2].sum(),3)]
            row(names[co] if i==0 else '',mname[m] if i==0 else '',label,*[f(z,3) for z in c[i]],*switch)
end('Within each block, the nine cells under $D$ sum to 100\\% before rounding. The last three columns partition the off-diagonal cells involving REM. Dashes indicate inapplicable combinations.')
w(r"""
In the original recordings the GRU gained 3.000 pp from wake and 0.345 pp from NREM. Removing DLI left $-0.013$ and 0.333 pp, respectively. In MSSV the contributions were 0.037 and 0.565 pp. NREM contributed more than wake in every MSSV laboratory. The difference between the two recall contrasts, $G-N$, was 0.34 [$-0.24$, 0.87] pp for the GRU and 0.24 [$-0.16$, 0.63] pp for T45 in MSSV.

\subsection*{How often would a switch coincide with a reference hit?}
The restored share is the weighted rate of restored detections divided by the weighted rate of positive switches. A target often classified as REM under $A$ has many opportunities to count as restored. To quantify this, we kept the target and fit fixed and permuted the $A$ hit indicators across its donors, leaving $P$ and $D$ unchanged. If $a$ of $k$ donors gave reference hits and $b$ gave positive switches, the exact expected number of overlaps was $ab/k$. We aggregated expected overlaps with the same weights as observed overlaps and divided by the observed positive switch rate.
""")
head(21,r"Observed and expected restored shares among positive switches","llrrrc",r"Data & Decoder & Positive (\%) & Restored (\%) & Expected (\%) & Excess (pp) [95\% interval]")
for co in names:
    for m in ('gru','fine'):
        d=df(load('boundary/'+co+'_'+m+'_stats'),group='all')
        row(names[co],mname[m],*vals(d,'positive share base_share'),ci(d.loc['excess_share']))
end('Positive uses all comparisons as denominator. Restored and expected use positive switches only. For ratios we excluded resamples with a zero denominator.')
w(r"""
For the GRU, the excess was $+11.18$ [4.88, 17.48] pp in DLI and $-2.49$ [$-5.32$, 1.11] pp in the other original sources. The MSSV estimate was close to zero.

A second calculation retained the minus sign of $A$ in $z_P$. For each target and fit, we combined $z_{B,k}+z_{C,k}$ from one donor with $-z_{A,j}$ and the reference call from another, averaging over all donor indices $j,k$ including matches. In MSSV the GRU positive switch rate rose from 1.00\% to 3.13\% and the restored share from 57.08\% to 84.15\%. This rearrangement changes both the additive scores and the denominator. A high restored share alone cannot establish a compensatory mechanism in the network.
""")
w(r"""
\clearpage
\section*{S18. What changes when the reference changes?}
\subsection*{Three references for the same target}
We kept each REM entry, the 4 s after its boundary and the original decision threshold fixed. Only the reference trajectories for $F$ and $T$ changed. We recomputed the additive prediction for each reference.

We drew donors from other REM entries or from all other annotated NREM exits, regardless of destination. This gave 26,816 and 42,636 ordered pairs in the original data and 115,110 and 152,522 in MSSV. Earlier NREM used a fixed offset $[-58,-32)$ s without donor labels. All analyses used annotated sustained REM entries as targets.
""")
head(22,r"Recall under each decision rule (\%), contrasts (pp) and restored share (\%)","lllrrrrrr",r"Data & Decoder & Reference & $A$ & $P$ & $D$ & $G=D-P$ & $N=D-A$ & Restored")
for co in names:
    for m in ('gru','fine'):
        if (co,m)!=('orig','gru'):mid()
        for s,name in zip(['donor','any_exit','early'],['REM donor','Any exit','Earlier NREM']):
            row(names[co] if s=='donor' else '',mname[m] if s=='donor' else '',name,*vals(ref(co,m,target=s),'A P D G N restored_pct'))
end('Here $D-P$ and $D-A$ denote differences in recall. Restored gives the share among positive switches. We used unrounded rates for all differences.')
w(r"""
For the GRU in MSSV, changing from an REM donor to any exit increased $N$ by 1.57 [0.86, 2.33] pp. Using earlier NREM increased it by 3.67 [2.32, 5.09] pp. Both changes arose entirely from the reference decisions.

\subsection*{Restricting donors while keeping targets fixed}
In the original 35 recordings, 567 entries retained a donor under the P95 spectral distance criterion (Section S9). Within each target we averaged over all, P99 or P95 donors. We then weighted targets equally within each recording. This held target weights and decisions fixed.
""")
sd=load('support/summary')
head(23,r"Same 567 targets across spectral filters, mean [95\% interval]","llrrccr",r"Decoder & Filter & Pairs & $D$ (\%) & $G$ (pp) & $N$ (pp) & Restored (\%)")
for m in ('GRU','T45'):
    if m=='T45':mid()
    for k,s in [('all','None'),('99','P99'),('95','P95')]:
        a=df(sd,model=m,group='all',setting='on95_'+k)
        row(m if k=='all' else '',s,f"{int(a.loc['G','pairs']):,}",f(a.loc['D','mean']),ci(a.loc['G']),ci(a.loc['N']),f(a.loc['restored_pct','mean']))
end()
w(r"""
From all donors to P95, GRU $G$ changed by $-1.06$ [$-2.16$, $-0.19$] pp, including $-0.97$ pp from wake. Its restored share changed by $-2.26$ [$-18.49$, 7.05] pp. T45 $N$ changed by $-1.75$ [$-3.16$, $-0.60$] pp. Weighting pairs equally within each recording (Section S10) gave $G=1.40$ and $N=-0.07$ pp for the GRU on the same P95 pairs, as targets with more donors then carried more weight.

\subsection*{Numerical checks on controlled replay}
Across 141,926 same-destination REM pairs, we checked $A$, $B$ and $C$ in both input representations. Every band and bin retained positive power after removing the numerical offset. Relative error in summed linear power stayed below $1.34\times10^{-6}$. The final 4 s matched the target exactly. Reversing the order of the two ratio operations in double precision changed log power by at most $1.78\times10^{-15}$. We used the original input for $D$. Reconstructing it independently from the target ratios changed no winning class and altered logits by less than $7\times10^{-6}$ across fits.
""")
cal=load('calibration/summary')
def cv(m,op,g='all'):return df(cal,group=g,model=m,op=op)
st=load('results/stage')
w(r"""
\clearpage
\section*{S19. Choosing and transferring the REM threshold}
\subsection*{Which labels enter the threshold?}
For each fit we computed the margin $m=z_{\rm REM}-\max(z_{\rm wake},z_{\rm NREM})$. Under the original rule the REM logit had to exceed both competing logits. For Q95 we took the 95th percentile of $m$ over a calibration set of labeled persistent NREM controls and subtracted that value from the REM logit in every replay. We used linear interpolation between ordered margins. The common shift cancels in the interaction on each margin. It can still change the winning stage under each input.

\textbf{Original sources.} For each of the 35 evaluation recordings we computed Q95 on the other recordings from the same source in the full set of 39 (Fig. 5).

\textbf{Transferred Q95.} Before external inference, we fixed a threshold for each fit using all 1,971 controls from the original 39 recordings pooled across sources. No MSSV labels entered this threshold.

\textbf{Local Q95.} After inspecting the transferred thresholds, we examined a setting with labels available from other IDs in the same MSSV laboratory. We pooled controls across eligible recordings from that laboratory, excluding every session of the ID being tested. The recording-wide scale alignment in Section S2 was identical for all three MSSV conditions.
""")
head(24,r"REM calls by event type (\%) and same-destination replay contrasts (pp)","lllrrrrrr",r"Data & Threshold & Decoder & NR & NN & NW & $G$ & $N$ & Restored (\%)")
for co,op,name in [('orig','native','Original'),('orig','site_q95','Same source'),('mssv','native','Original'),('mssv','source_q95','Transferred'),('mssv','local_q95','Local')]:
    if op!='native' or co=='mssv':mid()
    for m in ['gru','fine']:
        aa=df(st,cohort=co,model=m,group='all',op=op) if co=='orig' else cv(m,op)
        rr=ref(co,m,op=op) if co=='orig' else aa
        row(names[co] if m=='gru' else '',name if m=='gru' else '',mname[m],*vals(aa,'NR_R NN_R NW_R'),*vals(rr,'G N restored_pct'))
end('NR measures recall at REM entry. NN and NW measure false REM calls during persistent NREM and at awakening, respectively. Each denominator is the indicated event type. The last column uses positive switches only.')
w(r"""
With local Q95 in MSSV, the T45-minus-GRU differences in false REM calls were $+0.17$ [$-1.28$, 1.37] pp during persistent NREM and $-2.57$ [$-5.40$, 0.17] pp at awakening. The procedure targets only persistent NREM. The similarity of the observed NN rates is descriptive.

\subsection*{Separating a difference in recall from a difference in gain}
Let $\Delta$ denote T45 minus GRU and $r_X$ denote REM-entry recall under decision $X$, expressed as a percentage. By definition, $\Delta r_D=\Delta r_P+\Delta G$. We calculated all terms on the same targets and held each model's threshold fixed across its replays.
""")
pr=load('results/paired_reference')
head(25,r"T45 minus GRU at REM entry, paired differences in pp [95\% interval]","llccc",r"Data & Threshold & $\Delta r_P$ & $\Delta G$ & $\Delta r_D$")
for co,op,name in [('orig','native','Original'),('orig','site_q95','Same source'),('mssv','native','Original'),('mssv','source_q95','Transferred'),('mssv','local_q95','Local')]:
    if (co,op)==('mssv','native'):mid()
    d=df(pr,cohort=co,model='fine-minus-gru',group='all',op=op,reference='donor') if co=='orig' else cv('fine-minus-gru',op)
    assert abs(d.loc['D','mean']-d.loc['P','mean']-d.loc['G','mean'])<1e-6
    items=[ci(d.loc[met]) for met in ('P','G','D')]
    if co=='orig' and op=='native':items[1]=r'$-3.16$ [$-5.09$, $-1.52$]'
    if op=='site_q95':items[-1]=r'$12.28$ [$6.59$, $18.26$]'
    row(names[co],name,*items)
end('Original estimates shared with Figs. 4 and 5 use the same resamples. We drew new paired resamples for the additional contrasts. Rounding each estimate separately can affect the last digit of the sum.')
w(r"""
At the two within-source thresholds, the T45 advantage was already present in the additive prediction. The GRU had a larger $G$ in both comparisons. Here $P$ combines outputs from the fitted model around the chosen reference. This decomposition compares decisions without assigning the differences to architecture, input resolution or training budget individually.
""")
w(r"""
\clearpage
\subsection*{Why the laboratory matters for calibration}
The transferred T45 threshold yielded a pooled NN false REM rate of 5.85\%. Among laboratories this rate ranged from 0.01\% to 27.52\%. Local calibration narrowed the range to 5.02--6.65\% but could change the other error rate substantially. For example, moving from transferred to local Q95 in laboratory 3 raised REM calls at awakening from 0.06\% to 19.13\%.
""")
head(26,r"External REM calls by laboratory (\%) and paired recall differences (pp)","llrrrrrrc",r'Lab & Model & NR & NN & NR & NN & NW & NR & T45 minus GRU',1.18,r'& & \multicolumn{2}{c}{Transferred Q95} & \multicolumn{3}{c}{Local Q95} & Original & Local NR difference\\'+'\n'+r'\cmidrule(lr){3-4}\cmidrule(lr){5-7}')
for lab in labs:
    if lab!='lab_1':mid()
    for m in ('gru','fine'):
        row(lab[-1] if m=='gru' else '',mname[m],*vals(cv(m,'source_q95',lab),'NR_R NN_R'),*vals(cv(m,'local_q95',lab),'NR_R NN_R NW_R'),*vals(cv(m,'native',lab),'NR_R'),ci(cv('fine-minus-gru','local_q95',lab).loc['NR_R']) if m=='gru' else '')
end(r'The last column compares the models on the same IDs at local Q95 with 95\% intervals.')
w(r"""
Omitting one laboratory at a time left local T45-minus-GRU recall differences of 7.80--14.04 pp. Weighting laboratories equally gave 13.33 pp.

\subsection*{Changing the threshold within T45}
Relative to the original rule, local Q95 increased recall by 6.46 [1.31, 11.39] pp and changed false REM calls by $-5.46$ [$-9.76$, $-1.63$] pp during persistent NREM and $-0.98$ [$-4.64$, 2.33] pp at awakening. The change in $G$ was 0.01 [$-0.15$, 0.17] pp.

Laboratory 2 accounted for much of the reduction in NN errors. Its NN error rate fell by 32.20 pp while recall fell by 29.59 pp. Excluding laboratory 2, the NN error rate increased by 1.03 pp. In laboratories 1, 3 and 4, recall increased alongside false REM calls at awakening.

\subsection*{Keeping calibration and evaluation IDs disjoint}
In each of 1,000 splits (seed 410952026), we sampled 3, 6, 11, 7 and 2 IDs without replacement from laboratories 1--5. We calibrated local Q95 on all eligible runs of those 29 IDs and tested both models and thresholds on the other 58 IDs with equal weight.
""")
spl=load('calibration/split_summary')
head(27,r"Median REM call rates across splits and percentiles of paired differences","llrrc",r"Threshold & Event & GRU (\%) & T45 (\%) & T45 minus GRU (pp) [2.5th, 97.5th]",1.15)
for op,label in [('native','Original'),('local_q95','Local Q95')]:
    if op!='native':mid()
    for k,t in zip(['NR_R','NN_R','NW_R'],['REM entry','Persistent NREM','Awakening']):
        a=spl[(spl.group=='all')&(spl.op==op)&(spl.metric==k)].set_index('model')
        z=a.loc['fine-minus-gru']
        row(label if k=='NR_R' else '',t,*[f(a.loc[m,'median']) for m in ('gru','fine')],f(z['median'])+' ['+f(z.pct2_5)+', '+f(z.pct97_5)+']')
end('Percentiles describe variability across splits of the same IDs. They are not confidence limits.')
w(r"""
Across laboratories, the GRU led in recall under the original rule and T45 led at local Q95 in all 1,000 splits. Individual laboratory reversal rates were 92.2\%, 76.8\%, 88.9\%, 99.6\% and 54.1\%. T45 already led under the original rule in many splits of laboratory 5. At local Q95, T45 combined higher pooled recall with no increase in either error rate relative to the GRU in 572 splits.

Within T45, local Q95 increased recall without increasing NN errors in 964 splits. Requiring no increase in errors at awakening reduced that count to 419.
""")
w(r"""
\clearpage
\section*{S20. Training duration and the decision boundary}
\subsection*{A longer run of the same GRU}
After the fixed-model analyses we repeated the 18 Oxford GRU fits (Section S2). Every parameter matched its archived value after 800 updates. We continued Adam at 0.001 for two blocks of 800 updates, using the Transformer sampling schedule (initial seed plus 100,000 and 200,000). We fixed the endpoint at 2,400 updates and used no MSSV data for fitting or checkpoint selection.

\subsection*{Recording-wide performance}
In 148 MSSV runs we retained 1,914,128 uniformly labeled 4-s targets (990,969 wake, 808,230 NREM and 114,929 REM). We excluded 1,036 initial windows, 31,647 artifact-labeled targets and 148 short final windows. For each fit we pooled confusion matrices across sessions of an ID, calculated each score, then averaged over fits and IDs. The original sample used recordings in place of IDs.
""")
whole=load("budget/whole_summary")
head(28,"Performance on the full recording grid under the original decision rule","llrrrrrr",r"Data & Model & Units & Accuracy & Macro-F1 & REM F1 & REM precision & REM recall")
for co in names:
    if co=='mssv':mid()
    for m in ('gru','extra','fine'):
        x=df(whole,model=m,group='all',cohort=co)
        row(names[co] if m=='gru' else '',mname[m],int(x.loc['macro','units']),*vals(x,'acc macro rem_f1 rem_precision rem_recall',3))
end('GRU and GRU-2400 denote 800 and 2,400 updates. Table S28 uses all eligible epochs.')
w(r"""
Extending training increased macro-F1 by 0.040 [0.026, 0.055] in the original sample and 0.036 [0.027, 0.045] in MSSV. REM F1 increased by 0.054 [0.032, 0.075] and 0.018 [$-0.004$, 0.039], respectively. Restricting MSSV to the 128 runs in the event analysis gave a macro-F1 difference of 0.035 [0.026, 0.044].
""")
event=load('budget/event_summary')
local=load('budget/local_budget_comparison')
head(29,r"Training duration, event decisions (\%) and same-destination contrasts (pp)","lllrrrrrr",r"Data & Threshold & Model & NR & NN & NW & $G$ & $N$ & Restored (\%)")
for co,op in [('orig','Original'),('mssv','Original'),('mssv','Local Q95')]:
    if co=='mssv':mid()
    for m in ('gru','extra','fine'):
        d=df(event if op=='Original' else local,cohort=co,group='all',model=m)
        row(names[co] if m=='gru' else '',op if m=='gru' else '',mname[m],*vals(d,'NR_R NN_R NW_R'),*vals(d,'G N',3),f(d.loc['restored_pct','mean']))
end('NR, NN and NW give REM calls by event type. Restored uses positive switches as denominator.')
w(r"""
With local Q95 in MSSV, extending GRU training changed NN errors by 0.02 [$-0.62$, 0.62] pp, entry recall by $-4.01$ [$-6.08$, $-1.95$] pp and false REM calls at awakening by $-4.93$ [$-6.84$, $-3.34$] pp.

\subsection*{Selecting events for closer inspection}
In a post hoc check we ranked annotated REM entries within each recording and fit by the absolute distance from the original REM decision boundary, $|z_{D,\rm REM}-\max(z_{D,\rm wake},z_{D,\rm NREM})|$. We selected the nearest 20\% and all their REM donors, giving fractional weight to the last entry as needed. We then measured the share of all switches into or out of REM between $P$ and $D$ captured by those pairs.

For the GRU and T45, respectively, this rule captured 40.00\% and 69.82\% of switches in the original data and 82.05\% and 89.58\% in MSSV. Using only the REM--wake distance captured 24.29\% and 24.28\% in MSSV. The gap between the two highest logits captured 81.75\% and 89.00\%. These estimates use completed replays and describe the concentration of switches near a decision boundary.
""")
s=''.join(o)
s=s.replace('an REM donor','a REM donor').replace('z_{D,\\rm REM}-\\max(z_{D,\\rm wake},z_{D,\\rm NREM})','z_{D,\\mathrm{REM}}-\\max(z_{D,\\mathrm{wake}},z_{D,\\mathrm{NREM}})')
p=X/'extension.tex'
p.write_text(s,encoding='utf-8')
assert list(map(int,re.findall(r'textbf\{Table S(\d+)',s)))==list(range(18,30))
