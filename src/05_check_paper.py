from common import *
d=pd.read_excel(DATA/'reader'/'figshare_28529132_lunit.xlsx'); t=d.HPE==2; o=[]
for r in 'ABCD':
    for s in ('WO','With'):
        x=d[f'BIRADS_{r}.{s}']; k=x.notna(); p=x>=4
        tp,fp,fn,tn=[int((q&k).sum()) for q in (p&t,p&~t,~p&t,~p&~t)]
        o.append((r,s,tp,fp,fn,tn,tp/(tp+fn),tn/(tn+fp),tp/(tp+fp),tn/(tn+fn)))
r=pd.DataFrame(o,columns='reader session tp fp fn tn sens spec ppv npv'.split()).round(3); r.to_csv(OUT/'05_check_paper.csv',index=False); print(r.to_string())
