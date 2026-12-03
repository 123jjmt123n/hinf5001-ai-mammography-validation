"""Planning simulation: paired MRMC non-inferiority of sensitivity. All margins are ILLUSTRATIVE."""
from common import *
from scipy.stats import norm,t as T,multivariate_normal as mvn
from scipy.optimize import brentq
rng=np.random.default_rng(5001)
c=pd.read_csv(OUT/'04_viper_corr.csv').iloc[:,1:].mean().values
SENS=.75
def latent(phi,p):
    h=norm.ppf(p); f=lambda r:(mvn.cdf([h,h],cov=[[1,r],[r,1]])-p*p)/(p*(1-p))-phi
    return brentq(f,0,.99)
r1,r2,r3=[latent(x,SENS) for x in c]
vC=r3; vMC=max(r2-r3,0); vRC=max(r1-r3,0); vE=1-vC-vMC-vRC
RM=.15   # assumed reader-by-condition SD on latent scale
def sim(nr,nc,true,n=1000,sens=SENS):
    m0,m1=norm.ppf(sens)*np.sqrt(1+RM**2),norm.ppf(sens+true)*np.sqrt(1+RM**2)
    g=lambda *s:rng.standard_normal((n,)+s).astype('f4')
    C=g(nc,1)*vC**.5+g(nc,nr)*vRC**.5
    y=[(m+C+g(nc,1)*vMC**.5+g(1,nr)*RM+g(nc,nr)*vE**.5>0).astype('f4') for m in (m0,m1)]
    D=y[1]-y[0]; d=D.mean((1,2)); ci=D.mean(2); rj=D.mean(1)
    MSC=nr*ci.var(1,ddof=1); MSR=nc*rj.var(1,ddof=1)
    MSE=((D-ci[:,:,None]-rj[:,None,:]+d[:,None,None])**2).sum((1,2))/((nr-1)*(nc-1))
    V=np.maximum(MSC+MSR-MSE,np.maximum(MSC,MSR).clip(1e-9))/(nc*nr)
    df=(nc*nr*V)**2/(MSR**2/(nr-1)+MSC**2/(nc-1)+1e-12)
    hw=T.ppf(.975,np.maximum(df,nr-1))*np.sqrt(V)
    return d-hw,hw
rows=[]
for dl in (.05,.10):
    for nr in (4,8,12,16):
        for nc in (75,139,200,300,400):
            lo0,hw=sim(nr,nc,0.); lo3,_=sim(nr,nc,.05); loB,_=sim(nr,nc,-dl)
            rows.append((dl,nr,nc,(lo0>-dl).mean(),(lo3>-dl).mean(),(loB>-dl).mean(),hw.mean()))
r=pd.DataFrame(rows,columns='delta readers cancers power_no_diff power_AI_plus5pts type1_at_margin mean_halfwidth'.split()).round(3)
r.to_csv(OUT/'02_simulation.csv',index=False)
print('phi',c.round(3),'latent r1-3',round(r1,3),round(r2,3),round(r3,3)); print(r.to_string())
