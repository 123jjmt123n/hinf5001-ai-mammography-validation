from common import *
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import OneHotEncoder
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import ShuffleSplit,GroupShuffleSplit
from sklearn.metrics import roc_auc_score
# radiologist descriptors only: BI-RADS assessment excluded, no images
d=load_cbis(); F=['mass_shape','mass_margins','calc_type','calc_distribution','breast_density','subtlety','lesion']
X=d[F].fillna('NA').astype(str); y=d.y.values; g=d.patient_id.values
M={'logistic':lambda:LogisticRegression(max_iter=2000),'random forest':lambda:RandomForestClassifier(300,min_samples_leaf=1,n_jobs=-1,random_state=0)}
def fit(m,tr,te):
    p=make_pipeline(OneHotEncoder(handle_unknown='ignore'),M[m]()).fit(X.iloc[tr],y[tr]); return roc_auc_score(y[te],p.predict_proba(X.iloc[te])[:,1])
R=[]
for seed in range(50):
    for nm,sp in (('row',ShuffleSplit(1,test_size=.2,random_state=seed)),('patient',GroupShuffleSplit(1,test_size=.2,random_state=seed))):
        tr,te=next(sp.split(X,y,g if nm=='patient' else None)); sh=np.isin(g[te],g[tr]).mean()
        for m in M: R.append((seed,nm,m,fit(m,tr,te),sh))
r=pd.DataFrame(R,columns='seed split model auc shared_test_rows'.split()); r.to_csv(OUT/'03_leakage_runs.csv',index=False)
out=[r.groupby(['model','split']).agg(mean=('auc','mean'),sd=('auc','std'),shared=('shared_test_rows','mean')).round(4).to_string()]
w=r.pivot(index='seed',columns=['model','split'],values='auc')
for m in M: x=w[m]['row']-w[m]['patient']; out.append(f'{m}: row-patient AUC diff mean {x.mean():.4f}, 2.5-97.5 pct of runs {x.quantile(.025):.4f}..{x.quantile(.975):.4f}')
tr=np.where(d.split=='train')[0]; te=np.where(d.split=='test')[0]; ov=set(g[tr])&set(g[te])
tr2=np.array([i for i in tr if g[i] not in ov])
te2=np.array([i for i in te if g[i] not in ov])
for m in M: out.append(f'{m}: official split AUC {fit(m,tr,te):.4f}; 31 removed from train {fit(m,tr2,te):.4f}; removed from test {fit(m,tr,te2):.4f}')
(OUT/'03_leakage.txt').write_text('\n'.join(out)); print('\n'.join(out))
