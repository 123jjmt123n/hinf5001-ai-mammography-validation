"""Download the public data used here (not stored in this repository)."""
from common import DATA
import urllib.request, hashlib
B='https://www.cancerimagingarchive.net/wp-content/uploads/'
V='https://raw.githubusercontent.com/DIDSR/viperData/53db5bf25fe2c4636c5742620b16a0175b9db7c0/inst/data-raw/'
F={f'cbis/{t}_case_description_{s}_set.csv':B+f'{t}_case_description_{s}_set.csv' for t in ('mass','calc') for s in ('train','test')}
F['reader/figshare_28529132_lunit.xlsx']='https://ndownloader.figshare.com/files/52759598'
F['reader/viperObs455.csv']=V+'viperObs455.csv'
for p,u in F.items():
    o=DATA/p; o.parent.mkdir(parents=True,exist_ok=True)
    if not o.exists(): o.write_bytes(urllib.request.urlopen(urllib.request.Request(u,headers={'User-Agent':'Mozilla/5.0'})).read())
    print(p,hashlib.sha256(o.read_bytes()).hexdigest()[:16])

import io, zipfile
o=DATA/'uci'/'mammographic_masses.data'; o.parent.mkdir(parents=True,exist_ok=True)
if not o.exists():
    z=urllib.request.urlopen(urllib.request.Request('https://archive.ics.uci.edu/static/public/161/mammographic+mass.zip',headers={'User-Agent':'Mozilla/5.0'})).read()
    o.write_bytes(zipfile.ZipFile(io.BytesIO(z)).read('mammographic_masses.data'))
print('uci',hashlib.sha256(o.read_bytes()).hexdigest()[:16])
