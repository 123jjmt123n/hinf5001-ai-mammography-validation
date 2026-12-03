from common import *
d=load_cbis(); L=[]; P=lambda *a:L.append(' '.join(map(str,a)))
P('rows',len(d),'patients',d.patient_id.nunique())
for n,v in [('dup keys',d.duplicated(['patient_id','left_or_right_breast','image_view','lesion','abnormality_id']).sum())]: P(n,v)
S={(t,s):set(d[(d.lesion==t)&(d.split==s)].patient_id) for t in('mass','calc') for s in('train','test')}
P('overlap mass',len(S['mass','train']&S['mass','test']),'calc',len(S['calc','train']&S['calc','test']))
P('mass train & calc test',len(S['mass','train']&S['calc','test']),'| calc train & mass test',len(S['calc','train']&S['mass','test']))
ov=(S['mass','train']|S['calc','train'])&(S['mass','test']|S['calc','test'])
P('overlap patients',len(ov),'| rows of these in test',((d.split=='test')&d.patient_id.isin(ov)).sum())
P(pd.crosstab(d.dens,d.pathology,margins=True).to_string())
P('rows malignant % by density',d.groupby('dens').y.mean().round(3).to_dict())
# patient level
g=d.groupby('patient_id').agg(y=('y','max'),n=('y','size'),nd=('dens','nunique'))
P('patients with any malignant',int(g.y.sum()),'rows/patient median',g.n.median(),'max',g.n.max(),'patients in >1 density group',int((g.nd>1).sum()))
k=d.assign(D=d.dens).groupby(['patient_id','left_or_right_breast']).agg(y=('y','max'),nd=('dens','nunique'),D=('D','first'))
P('breasts',len(k),'with inconsistent density group',int((k.nd>1).sum())); P(pd.crosstab(k.D,k.y,margins=True).to_string())
for c in ('mass_shape','mass_margins','calc_type','calc_distribution'):
    m=d[d.lesion==c[:4]]; P('missing within own lesion type',c,int(m[c].isna().sum()),'/',len(m))
P('BI-RADS assessment (original annotators) x pathology'); P(pd.crosstab(d.assessment,d.pathology).to_string())
(OUT/'01_audit.txt').write_text('\n'.join(L),encoding='utf-8'); print('\n'.join(L))
