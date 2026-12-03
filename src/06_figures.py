from common import *
import re, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BG='#F8FBFF'; INK='#1F2F40'; MUT='#5F6E7D'; BL='#2F6FB5'; OR='#C0622F'; GR='#D5DEE8'
plt.rcParams.update({'font.family':'Arial','font.size':16,'text.color':INK,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':INK,'axes.edgecolor':GR,'figure.facecolor':BG,'axes.facecolor':BG,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
F=OUT/'figures'
def new(h=4.6): f,a=plt.subplots(figsize=(10,h)); a.tick_params(length=0); a.set_axisbelow(True); return f,a
def save(f,n,note):
    f.text(.02,.015,note,fontsize=11.5,color=MUT,ha='left',va='bottom'); f.savefig(F/n,dpi=220,facecolor=BG); plt.close(f)
# 1 overlap
d=load_cbis(); S={(t,s):set(d[(d.lesion==t)&(d.split==s)].patient_id) for t in('mass','calc') for s in('train','test')}
lab=['Mass files only','Calcification files only','Mass training + calc. test','Calc. training + mass test']
val=[len(S[a]&S[b]) for a,b in [(('mass','train'),('mass','test')),(('calc','train'),('calc','test')),(('mass','train'),('calc','test')),(('calc','train'),('mass','test'))]]
f,a=new(); a.barh(lab[::-1],val[::-1],color=BL,height=.5); a.set_xlim(0,22); a.set_xticks([]); a.spines['bottom'].set_visible(False)
for i,v in enumerate(val[::-1]): a.text(v+.3,i,str(v),va='center',fontweight='bold',fontsize=18)
a.set_xlabel('Patients in both training and test'); f.subplots_adjust(left=.3,right=.97,top=.96,bottom=.24)
save(f,'fig1_overlap_source.png',f'CBIS-DDSM metadata. Total overlap: {sum(val)} patients ({sum(val)/d.patient_id.nunique():.2%} of {d.patient_id.nunique():,}).')
# 2 leakage
r=pd.read_csv(OUT/'03_leakage_runs.csv'); f,a=new()
for i,m in enumerate(['logistic','random forest']):
    q=r[r.model==m].groupby('split').auc.mean(); y=1-i
    a.plot([q.patient,q.row],[y,y],color=GR,lw=4,zorder=1)
    for s,c in (('patient',BL),('row',OR)): a.scatter(q[s],y,s=190,color=c,zorder=3,edgecolor=BG,lw=2)
    a.text(q.patient-.004,y,f'{q.patient:.3f}',ha='right',va='center',fontweight='bold'); a.text(q.row+.004,y,f'{q.row:.3f}',ha='left',va='center',fontweight='bold')
a.scatter([],[],s=150,color=BL,label='Split by patient'); a.scatter([],[],s=150,color=OR,label='Split by row'); a.legend(frameon=False,loc='upper center',ncol=2,bbox_to_anchor=(.45,1.2))
a.set_yticks([1,0],['Logistic regression','Random forest']); a.set_ylim(-.5,1.5); a.set_xlim(.77,.91); a.grid(axis='x',color=GR,lw=.8); a.set_xlabel('Mean test AUC (axis starts at 0.77)')
f.subplots_adjust(left=.22,right=.97,top=.86,bottom=.27)
save(f,'fig2_row_vs_patient_split.png','50 random 80/20 splits. Models use annotation fields only; no images, not an AI reader.')
# 3 readers
T=(OUT/'04_readers.txt').read_text(encoding='utf-8')
def get(nm,k):
    b=T[T.index(nm+':'):]; return [100*float(x) for x in re.search(re.escape(k)+r': (\S+) \[(\S+),(\S+)\]',b).groups()]
names=[('Readers C + D (main)','PRIMARY readers C+D'),('All 4 readers','All 4, labels as published'),('C + D, dense','C+D dense'),('C + D, non-dense','C+D non-dense')]
f,ax=plt.subplots(1,2,figsize=(10,4.6),sharey=True)
for a,k,t,c in ((ax[0],'sens DIFF','Sensitivity change',BL),(ax[1],'FP DIFF','False-positive rate change',OR)):
    a.tick_params(length=0); a.axvline(0,color=MUT,lw=1.2); a.grid(axis='x',color=GR,lw=.8); a.set_axisbelow(True)
    for i,(n,key) in enumerate(names):
        e,l,h=get(key,k); y=3-i; a.plot([l,h],[y,y],color=c,lw=2.5); a.scatter(e,y,s=110,color=c,zorder=3,edgecolor=BG,lw=2); a.text(h+.6 if k[0]=='s' else h+.5,y,f'{e:+.1f}',va='center',fontsize=14,fontweight='bold')
    a.set_title(t,fontsize=16,fontweight='bold',loc='left'); a.set_xlabel('Percentage points (with AI − without)',fontsize=12.5)
ax[0].set_xlim(-6,26); ax[1].set_xlim(-9,6); ax[0].set_yticks([3,2,1,0],[n for n,_ in names]); ax[0].set_ylim(-.5,3.5)
f.subplots_adjust(left=.23,right=.98,top=.9,bottom=.28,wspace=.1)
save(f,'fig3_reader_with_without_AI.png','Our reanalysis of public data (Ramli Hamid 2025): 434 breasts, 76 cancers. 95% intervals, inferred patient clusters.\nReaders A and B have a suspected labeling problem. Positive = BI-RADS 4 or 5. Density groups are small.')
# 4 power
p=pd.read_csv(OUT/'02_simulation.csv'); p=p[p.delta==.10]; f,a=new()
for n,c in zip((4,8,12,16),('#9CC3E8','#5F9AD3','#2F6FB5','#173F6B')):
    q=p[p.readers==n]; a.plot(q.cancers,q.power_no_diff*100,color=c,lw=2.5,marker='o',ms=8,mec=BG,label=f'{n} readers')
    a.text(408,q.power_no_diff.iloc[-1]*100+{16:3.5,12:-1.5,8:-2}.get(n,0),f'{n} readers',va='center',fontsize=15)
a.axhline(80,color=MUT,lw=1,ls=(0,(4,3))); a.text(408,75,'80% power',fontsize=12.5,color=MUT); a.set_xlim(65,470); a.set_ylim(0,106); a.set_xticks([75,139,200,300,400]); a.set_yticks([0,20,40,60,80,100],['0%','20%','40%','60%','80%','100%']); a.grid(axis='y',color=GR,lw=.8)
a.set_xlabel('Cancer cases'); a.set_ylabel('Power')
f.subplots_adjust(left=.11,right=.98,top=.97,bottom=.27)
save(f,'fig4_power_by_readers.png','Planning simulation, not study results. Illustrative margin δ = 10 points; AI assumed equal to current reading;\n75% sensitivity; correlations from VIPER; reader-by-condition variation assumed. Clinical team has not set δ.')
# 5 VIPER
v=pd.read_csv(DATA/'reader'/'viperObs455.csv',low_memory=False); v=v[(v.desc=='screeningLowP')&(v.modalityID=='FFDM')].drop_duplicates(['readerID','caseID'])
g=v.assign(y=v.Ctype=='cancer',rec=v.recall==1).groupby(['readerID','y']).rec.mean().unstack()*100
f,a=new(); a.scatter(g[False],g[True],s=130,color=BL,edgecolor=BG,lw=1.5); a.set_xlim(0,80); a.set_ylim(30,100); a.grid(color=GR,lw=.8)
a.set_xlabel('Recall rate among non-cancers (%)'); a.set_ylabel('Sensitivity (%)')
a.text(.97,.06,f'Sensitivity {g[True].min():.0f}% to {g[True].max():.0f}%\nacross {len(g)} radiologists',transform=a.transAxes,ha='right',fontsize=16,fontweight='bold')
f.subplots_adjust(left=.11,right=.97,top=.96,bottom=.25)
save(f,'fig5_radiologist_variation.png','FDA VIPER data, low-prevalence screening sub-study, FFDM, dense breasts, no AI. Each dot is one radiologist; axis starts at 30%.')
