import os;ZIEL=os.environ.get('SPX_ZIEL','J032557');RA,DE=map(float,os.environ.get('SPX_ORT','51.489627,27.576738').split(','));
import json,re,time,sys,numpy as np,warnings;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from spherex_suche import *
O=Path(ZIEL+'/SPHEREx');ra,de=RA,DE;N=json.loads((O/'nah.json').read_text());t0=time.time()
K=[re.sub(r'/4/(level2_\w+?_\dD)4_',lambda m:f'/{d}/{m[1]}{d}_',k) for v in N.values() for k in v for d in range(1,7)]
print('Kandidaten',len(K),K[0])
with ThreadPoolExecutor(36) as P:R=list(P.map(head,K))
H=[]
for k,h in R:
    if not h or 'CRVAL1' not in h:continue
    p=pix(h,ra,de)
    if p and p[2]<4 and 6<p[0]<2033 and 6<p[1]<2033:H.append((k,p[0],p[1],float(h.get('MJD-AVG') or 0),h.get('_end')))
print('Kopfdaten ok',sum(1 for k,h in R if h and 'CRVAL1' in h),'Treffer',len(H),round(time.time()-t0),'s');from collections import Counter;print(Counter(re.search(r'D(\d)_',h[0])[1] for h in H),sorted({int(h[3]) for h in H}))
(O/'treffer.json').write_text(json.dumps(H))
if ZIEL!='J032557':sys.exit()
# Aufbau einer Datei
k=H[0][0];off=0;sz=int(s.head(B+k).headers['Content-Length']);n=0
while off<sz and n<12:
    b=s.get(B+k,headers={'Range':f'bytes={off}-{off+34559}'},timeout=25).content;h={};e=None
    for i in range(0,len(b)-79,80):
        c=b[i:i+80].decode('ascii','replace')
        if c[8]=='=':h.setdefault(c[:8].strip(),c[10:].split('/')[0].strip(" '"))
        if c[:4]=='END ':e=i+80;break
    if e is None:print('Kopf zu lang',off);break
    hl=e+(-e%2880);dl=abs(int(h['BITPIX']))//8*int(np.prod([int(h[f'NAXIS{j+1}']) for j in range(int(h['NAXIS']))])) if int(h['NAXIS']) else 0;dl=(dl+int(h.get('PCOUNT',0)));print(n,h.get('EXTNAME'),h['BITPIX'],[h.get(f'NAXIS{j}') for j in(1,2,3)],'daten ab',off+hl,h.get('BUNIT'),[h.get(z) for z in('TTYPE1','TFORM1','TDIM1','TTYPE3','TFORM3','TDIM3')] if h.get('XTENSION')=='BINTABLE' else '');off+=hl+dl+(-dl%2880);n+=1
print({x:h.get(x) for x in h if 'WAVE' in x or 'VERSION' in x})
for p in('dr1/spectral_wcs/','dr1/l3_flux_corrections/'):
    A,_=ls(p);A2,_=ls(A[-1]);print(A[-1],len(A2),ls(A2[0])[1])
