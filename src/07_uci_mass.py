"""UCI Mammographic Mass: feature models vs physicians' BI-RADS on the SAME masses.
Features are human-coded (age, shape, margin, mass density); no image is read. BI-RADS is never a model input."""
from common import *
from sklearn.pipeline import make_pipeline
from sklearn.compose import make_column_transformer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.impute import SimpleImputer
from sklearn.linear_model import LogisticRegression
from sklearn.ensemble import RandomForestClassifier
from sklearn.model_selection import RepeatedStratifiedKFold, StratifiedKFold, StratifiedGroupKFold, cross_val_predict
from sklearn.metrics import roc_auc_score, roc_curve
d=pd.read_csv(DATA/'uci'/'mammographic_masses.data',header=None,names='birads age shape margin density y'.split(),na_values='?')
L=[]; P=lambda *a:L.append(' '.join(map(str,a)))
P('rows',len(d),'exact duplicate rows',int(d.duplicated().sum()),'| BI-RADS outside 1-5 or missing (excluded):',int((~d.birads.isin(range(1,6))).sum()))
d=d[d.birads.isin(range(1,6))].reset_index(drop=True); y=d.y.values; b=d.birads.values
X=d[['age','shape','margin','density']]
P('analysed',len(d),'malignant',int(y.sum()),'benign',int((y==0).sum()))
def pre(cols):
    t=[]
    if 'age' in cols: t.append((make_pipeline(SimpleImputer(strategy='median'),StandardScaler()),['age']))
    c=[k for k in cols if k!='age']
    if c: t.append((make_pipeline(SimpleImputer(strategy='constant',fill_value=-1),OneHotEncoder(handle_unknown='ignore')),c))
    return make_column_transformer(*t)
A=list(X.columns)
M={'logistic':lambda:make_pipeline(pre(A),LogisticRegression(max_iter=2000)),
   'random forest':lambda:make_pipeline(pre(A),RandomForestClassifier(500,min_samples_leaf=5,random_state=0,n_jobs=-1)),
   'age only':lambda:make_pipeline(pre(['age']),LogisticRegression(max_iter=2000))}
R=10
def oof(m,groups=None):
    out=np.zeros((R,len(d)))
    for r in range(R):
        cv=StratifiedKFold(10,shuffle=True,random_state=r) if groups is None else StratifiedGroupKFold(10,shuffle=True,random_state=r)
        for tr,te in cv.split(X,y,groups): out[r,te]=M[m]().fit(X.iloc[tr],y[tr]).predict_proba(X.iloc[te])[:,1]
    return out
O={m:oof(m) for m in M}
G=d[A+['y']].fillna(-1).astype(str).agg('|'.join,axis=1).factorize()[0]
OG={m:oof(m,G) for m in ('logistic','random forest')}
rng=np.random.default_rng(5001); ix=[rng.integers(0,len(d),len(d)) for _ in range(2000)]
def ci(f): v=np.array([f(i) for i in ix if 0<y[i].sum()<len(i)]); return np.percentile(v,[2.5,97.5])
def au(S): return lambda i:np.mean([roc_auc_score(y[i],s[i]) for s in S])
P('\nAUC (10x repeated 10-fold CV; bootstrap 95% CI over masses)')
allx=np.arange(len(d)); fb=au([b]); P('physician BI-RADS',round(fb(allx),3),ci(fb).round(3))
for m in M:
    f=au(O[m]); g=lambda i:f(i)-fb(i)
    P(m,round(f(allx),3),ci(f).round(3),'| minus BI-RADS',round(g(allx),3),ci(g).round(3))
for m in OG: P(m,'identical feature+outcome rows kept in one fold:',round(au(OG[m])(allx),3))
u=d.drop_duplicates().index.values
for m in ('logistic','random forest'): P(m,'evaluated on distinct rows only',round(au(OG[m])(u),3),'BI-RADS',round(fb(u),3),'n',len(u))
P('\nPhysician operating points'); 
for k in (3,4,5): P(f'BI-RADS>={k}: sens {(b>=k)[y==1].mean():.3f} spec {(b<k)[y==0].mean():.3f}')
P('\nModel at a threshold set in TRAINING folds to match training BI-RADS sensitivity')
def matched(m,k,r):
    pred=np.zeros(len(d),bool)
    for tr,te in StratifiedKFold(10,shuffle=True,random_state=r).split(X,y):
        ps=cross_val_predict(M[m](),X.iloc[tr],y[tr],cv=StratifiedKFold(5,shuffle=True,random_state=r),method='predict_proba')[:,1]
        fpr,tpr,th=roc_curve(y[tr],ps); t=th[np.argmax(tpr>=(b[tr]>=k)[y[tr]==1].mean())]
        pred[te]=M[m]().fit(X.iloc[tr],y[tr]).predict_proba(X.iloc[te])[:,1]>=t
    return pred
for m in ('logistic','random forest'):
    for k in (4,5):
        Z=np.array([matched(m,k,r) for r in range(3)])
        s=lambda i:Z[:,i][:,y[i]==1].mean(); c=lambda i:1-Z[:,i][:,y[i]==0].mean()
        ds=lambda i:s(i)-(b[i]>=k)[y[i]==1].mean(); dc=lambda i:c(i)-(b[i]<k)[y[i]==0].mean()
        P(m,f'vs BI-RADS>={k}: model sens {s(allx):.3f} spec {c(allx):.3f} | diff sens {ds(allx):+.3f}',ci(ds).round(3),f'spec {dc(allx):+.3f}',ci(dc).round(3))
(OUT/'07_uci_mass.txt').write_text('\n'.join(L),encoding='utf-8'); print('\n'.join(L))
np.savez(OUT/'07_uci_scores.npz',y=y,b=b,**{k.replace(' ','_'):v.mean(0) for k,v in O.items()})
