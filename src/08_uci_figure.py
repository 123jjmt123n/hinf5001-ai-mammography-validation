from common import *
import re, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BG='#F8FBFF'; INK='#1F2F40'; MUT='#5F6E7D'; BL='#2F6FB5'; OR='#C0622F'; GR='#D5DEE8'
plt.rcParams.update({'font.family':'Arial','font.size':16,'text.color':INK,'axes.labelcolor':INK,'xtick.color':MUT,'ytick.color':INK,'axes.edgecolor':GR,'figure.facecolor':BG,'axes.facecolor':BG,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False})
T=(OUT/'07_uci_mass.txt').read_text(encoding='utf-8')
def row(n):
    m=re.search(r'^'+n+r' ([\d.]+) \[([\d.]+)\s+([\d.]+)\s*\]',T,re.M); return [float(x) for x in m.groups()]
R=[('Physician BI-RADS','physician BI-RADS',OR),('Logistic regression','logistic',BL),('Random forest','random forest',BL),('Age only','age only',BL)]
f,a=plt.subplots(figsize=(10,4.6)); a.tick_params(length=0); a.set_axisbelow(True); a.grid(axis='x',color=GR,lw=.8)
for i,(n,k,c) in enumerate(R):
    e,l,h=row(k); y=3-i; a.plot([l,h],[y,y],color=c,lw=2.5); a.scatter(e,y,s=140,color=c,zorder=3,edgecolor=BG,lw=2); a.text(h+.004,y,f'{e:.3f}',va='center',fontweight='bold')
a.set_yticks([3,2,1,0],[r[0] for r in R]); a.set_ylim(-.5,3.5); a.set_xlim(.69,.93); a.set_xlabel('AUC with 95% interval (axis starts at 0.69)')
f.subplots_adjust(left=.25,right=.97,top=.97,bottom=.28)
f.text(.02,.015,'UCI Mammographic Mass: 942 masses, 432 malignant. Models use age, shape, margin and mass density; no images, no BI-RADS.\nNo patient IDs. On 670 distinct rows: logistic 0.807, BI-RADS 0.780, random forest 0.774.',fontsize=11.5,color=MUT,va='bottom')
f.savefig(OUT/'figures'/'fig6_uci_vs_physicians.png',dpi=220,facecolor=BG)
