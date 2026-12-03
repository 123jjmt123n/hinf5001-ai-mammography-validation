from common import *
from sklearn.metrics import cohen_kappa_score
from scipy.stats import binomtest
rng=np.random.default_rng(5001); L=[]; P=lambda *a:L.append(' '.join(map(str,a)))
# ---------- A: readers with / without AI (Ramli Hamid 2025, figshare)
d=pd.read_excel(DATA/'reader'/'figshare_28529132_lunit.xlsx'); t=(d.HPE==2).values
cl=[0]
for i in range(1,len(d)):
    a,b=d.iloc[i-1],d.iloc[i]
    same=a.AGE==b.AGE and a.ethnicity==b.ethnicity and a.Side!=b.Side and not(i>1 and cl[-1]==cl[-2])
    cl.append(cl[-1] if same else cl[-1]+1)
cl=np.array(cl); nc=cl[-1]+1; P('A: breasts',len(d),'cancers',t.sum(),'inferred patients (no ID in file)',nc)
B=lambda r,s:d[f'BIRADS_{r}.{s}']
pairs=[(a,b,cohen_kappa_score(B(a,'WO').fillna(0).astype(str),B(b,'With').fillna(0).astype(str))) for a in 'ABCD' for b in 'ABCD']
P('kappa BI-RADS WO(row reader) vs With(col reader):',{a+b:round(k,2) for a,b,k in pairs})
idx=[np.where(cl==c)[0] for c in range(nc)]
def pos(r,s): x=B(r,s); return np.where(x.isna(),np.nan,(x>=4))
def analyse(name,prs,mask=None):
    mask=np.ones(len(d),bool) if mask is None else mask
    W=np.column_stack([pos(a,'WO') for a,_ in prs]); A=np.column_stack([pos(b,'With') for _,b in prs])
    ok=~(np.isnan(W)|np.isnan(A)); W=np.where(ok,W,np.nan); A=np.where(ok,A,np.nan)
    def st(ix):
        c=ix[t[ix]&mask[ix]]; n=ix[~t[ix]&mask[ix]]
        f=lambda M,i:np.nanmean(np.nanmean(M[i],0))
        return np.array([f(W,c),f(A,c),f(A,c)-f(W,c),f(W,n),f(A,n),f(A,n)-f(W,n)])
    e=st(np.arange(len(d))); bs=np.array([st(np.concatenate([idx[k] for k in rng.integers(0,nc,nc)])) for _ in range(2000)])
    lo,hi=np.percentile(bs,[2.5,97.5],axis=0)
    P(f'{name}: cancers {int((t&mask).sum())} non {int((~t&mask).sum())}')
    for i,n in enumerate(['sens without','sens with','sens DIFF','FP without','FP with','FP DIFF']): P(f'   {n}: {e[i]:.3f} [{lo[i]:.3f},{hi[i]:.3f}]')
own=[(r,r) for r in 'ABCD']
analyse('All 4, labels as published',own)
analyse('PRIMARY readers C+D',[('C','C'),('D','D')])
for r in 'ABCD': analyse('reader '+r,[(r,r)])
analyse('What-if A/B swapped in With session',[('A','B'),('B','A'),('C','C'),('D','D')])
dn=(d['filter_$']==1).values
analyse('C+D dense',[('C','C'),('D','D')],dn); analyse('C+D non-dense',[('C','C'),('D','D')],~dn)
# ---------- B: VIPER, no AI
v=pd.read_csv(DATA/'reader'/'viperObs455.csv',low_memory=False)
P('B: VIPER (455-day truth) rows',len(v)); key=['desc','readerID','caseID','modalityID']
P('duplicate reads',int(v.duplicated(key).sum())); v=v.drop_duplicates(key,keep='first')
v['y']=(v.Ctype=='cancer').astype(int); v['rec']=(v.recall==1).astype(int)
P('score check recall vs score>100 agree',((v.score>100).astype(int)==v.rec).mean().round(4))
for nm,g in v.groupby('desc'):
    r=g.groupby(['readerID','modalityID','y']).rec.mean().unstack(['modalityID','y'])
    P(nm,'readers',g.readerID.nunique(),'cancer cases',g[g.y==1].caseID.nunique(),'non',g[g.y==0].caseID.nunique(),
      'prev %.2f'%g.y.mean(),'| sens FFDM %.3f SFM %.3f | recall of non-cancer FFDM %.3f SFM %.3f'%(r['FFDM',1].mean(),r['SFM',1].mean(),r['FFDM',0].mean(),r['SFM',0].mean()),
      '| FFDM reader sens range %.2f-%.2f, FP range %.2f-%.2f'%(r['FFDM',1].min(),r['FFDM',1].max(),r['FFDM',0].min(),r['FFDM',0].max()))
# AUC check against paper (largest difference 0.047)
from scipy.stats import rankdata
def auc(s,y):
    n1=y.sum(); n0=len(y)-n1; return (rankdata(s)[y==1].sum()-n1*(n1+1)/2)/(n1*n0)
for nm,g in v.groupby('desc'):
    a=g.groupby(['readerID','modalityID'])[['score','y']].apply(lambda x:auc(x.score.values,x.y.values)).unstack(); P('AUC',nm,a.mean().round(3).to_dict())
# covariance inputs for simulation: cancers, pooled over substudies
rows=[]
for nm,g in v[v.y==1].groupby('desc'):
    r1=[];r2=[];r3=[]
    for cid,h in g.groupby('caseID'):
        W=h.pivot(index='readerID',columns='modalityID',values='rec')
        for a in range(len(W)):
            for b in range(len(W)):
                x=W.iloc[a];z=W.iloc[b]
                if 'FFDM' in W and 'SFM' in W:
                    if a==b: r1.append((x.FFDM,z.SFM))
                    else: r3.append((x.FFDM,z.SFM))
                if a<b:
                    for m in W.columns: r2.append((x[m],z[m]))
    f=lambda q:np.array([k for k in q if not np.isnan(k).any()])
    q=[f(r1),f(r2),f(r3)]; rows.append([nm]+[np.corrcoef(np.vstack([x,x[:,::-1]]).T)[0,1] for x in q])
c=pd.DataFrame(rows,columns='study same_reader_diff_mod diff_reader_same_mod diff_reader_diff_mod'.split()); P(c.round(3).to_string()); c.to_csv(OUT/'04_viper_corr.csv',index=False)
(OUT/'04_readers.txt').write_text('\n'.join(L),encoding='utf-8'); print('\n'.join(L))
# case-pair-weighted pooled AUC (closer to iMRMC U-statistic) for comparison with the paper
for nm,g in v.groupby('desc'):
    o={}
    for m,h in g.groupby('modalityID'):
        n=w=0
        for _,x in h.groupby('readerID'):
            k=x.y.sum()*(len(x)-x.y.sum())
            if k: n+=auc(x.score.values,x.y.values)*k; w+=k
        o[m]=round(n/w,3)
    print('pooled AUC',nm,o,'prev %.3f'%g.y.mean(),'SFM-FFDM %.3f'%(o['SFM']-o['FFDM']))
