from pathlib import Path
import pandas as pd, numpy as np
ROOT=Path(__file__).resolve().parents[1]; DATA=ROOT/'data'; OUT=ROOT/'results'
def load_cbis():
    D=[]
    for t in ('mass','calc'):
        for s in ('train','test'):
            d=pd.read_csv(DATA/'cbis'/f'{t}_case_description_{s}_set.csv')
            d.columns=d.columns.str.strip().str.replace(' ','_')
            d['lesion']=t; d['split']=s; D.append(d)
    d=pd.concat(D,ignore_index=True)
    d['y']=(d.pathology=='MALIGNANT').astype(int)
    d['dens']=d.breast_density.map({0:'unknown',1:'non-dense',2:'non-dense',3:'dense',4:'dense'})
    return d
