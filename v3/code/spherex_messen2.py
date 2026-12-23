"""SPHEREx-DR1: Blendenphotometrie fuer J032557 und Kontrollsterne aus kleinen Ausschnitten. Zweite Kontrollgruppe, Ausgabe phot2.json"""
import os;ZIEL=os.environ.get('SPX_ZIEL','J032557');RA,DE=map(float,os.environ.get('SPX_ORT','51.489627,27.576738').split(','));
import json,re,time,sys,numpy as np,warnings;warnings.filterwarnings('ignore')
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from spherex_suche import *
O=Path(ZIEL+'/SPHEREx');t0=time.time();Z=O/'schnitte2';Z.mkdir(exist_ok=True)
C=[c for c in json.loads((O/'kontrollen.json').read_text()) if c[3]<=10.4 or c[0] in('118010823527384832','118791240561369600')]
if ZIEL!='J032557':C=json.loads((O/'kontrollen.json').read_text())[7:]
ST=[(c[0],c[1],c[2]) for c in C]
N=json.loads((O/'nah.json').read_text());T=json.loads((O/'treffer.json').read_text());hw=11
KEY=json.loads((O/'koepfe.json').read_text()) if (O/'koepfe.json').exists() else None
def rng(k,a,n):return s.get(B+k,headers={'Range':f'bytes={a}-{a+n-1}'},timeout=30).content
# Felder, in denen das Ziel liegt; Kontrollen liegen < 0,7 Grad daneben und damit meist im selben Bild
def job(t):
    k=t[0];f=Z/(k.split('/')[-1][:-5]+'.json')
    if f.exists():return json.loads(f.read_text())
    if time.time()-t0>95:return [dict(err='Zeit')]
    try:
        hb=rng(k,2880,46080).decode('ascii','replace');h={};he=None
        for i in range(0,len(hb)-79,80):
            c=hb[i:i+80]
            if c[8]=='=':h.setdefault(c[:8].strip(),c[10:].split('/')[0].strip(" '"))
            if c[:4]=='END ':he=i+80;break
        if he is None or h.get('EXTNAME')!='IMAGE' or h['NAXIS1']!='2040':raise ValueError('Kopf')
        dat=2880+he+(-he%2880);t[3]=float(h.get('MJD-AVG') or 0)
        q=s.get(B+k,headers={'Range':'bytes=-11520'},timeout=30).content
        i=q.rfind(b'XTENSION');w={}
        for jj in range(i,len(q)-79,80):
            c=q[jj:jj+80].decode('ascii','replace')
            if c[8]=='=':w[c[:8].strip()]=c[10:].split('/')[0].strip(" '")
            if c[:4]=='END ':break
        if w['EXTNAME']!='WCS-WAVE':raise ValueError('Tabelle')
        st=jj+80+((-(jj+80-i))%2880);nx,ny=int(w['TFORM1'][:-1]),int(w['TFORM2'][:-1]);tab=q[st:st+4*(nx+ny+2*nx*ny)]
        X=np.frombuffer(tab[:4*nx],'>i4');Y=np.frombuffer(tab[4*nx:4*(nx+ny)],'>i4');V=np.frombuffer(tab[4*(nx+ny):],'>f4').reshape(ny,nx,2)
        out=[]
        for n,ra,de in ST:
            p=pix(h,ra,de)
            if not p or p[2]>4 or not(hw+1<p[0]<2039-hw-1 and hw+1<p[1]<2039-hw-1):continue
            x0,y0=int(round(p[0])),int(round(p[1]));raw=rng(k,dat+(y0-hw)*8160+(x0-hw)*4,2*hw*8160+(2*hw+1)*4)
            a=np.array([np.frombuffer(raw[r*8160:r*8160+(2*hw+1)*4],'>f4') for r in range(2*hw+1)],float)
            fx,fy=p[0]+1,p[1]+1;ix=int(np.clip(np.searchsorted(X,fx)-1,0,nx-2));iy=int(np.clip(np.searchsorted(Y,fy)-1,0,ny-2));u=(fx-X[ix])/(X[ix+1]-X[ix]);w=(fy-Y[iy])/(Y[iy+1]-Y[iy])
            lam,bw=(1-w)*((1-u)*V[iy,ix]+u*V[iy,ix+1])+w*((1-u)*V[iy+1,ix]+u*V[iy+1,ix+1])
            out.append(dict(dat=dat,n=n,lam=float(lam),bw=float(bw),mjd=t[3],D=int(re.search(r'D(\d)_',k)[1]),x=p[0]-x0,y=p[1]-y0,a=np.round(a,4).tolist()))
        f.write_text(json.dumps(out));return out
    except Exception as e:return [dict(err=repr(e)[:80])]
with ThreadPoolExecutor(24) as P:R=sum(P.map(job,T),[])
E_=[r for r in R if 'err' in r];R=[r for r in R if 'n' in r];from collections import Counter;print(Counter((r['D'],r['dat']) for r in R if r['n']==ST[0][0]),{d:(round(min(r['lam'] for r in R if r['D']==d),2),round(max(r['lam'] for r in R if r['D']==d),2)) for d in range(1,7) if any(r['D']==d for r in R)});print('Schnitte',len(R),'Fehler',len(E_),E_[:2],round(time.time()-t0),'s')
g=np.arange(-hw,hw+1);sub=(np.arange(10)-4.5)/10
def phot(r,rad=2.5):
    a=np.array(r['a']);X,Y=np.meshgrid(g,g);d=np.hypot(X-r['x'],Y-r['y']);k=(d>5)&(d<11)&np.isfinite(a);b=a[k];m=np.ones(b.size,bool)
    for _ in range(5):md=np.median(b[m]);sd=1.4826*np.median(abs(b[m]-md));m=abs(b-md)<3*sd
    W=np.zeros_like(a)
    for i in sub:
        for j in sub:W+=np.hypot(X+i-r['x'],Y+j-r['y'])<rad
    W/=100;ok=np.isfinite(a[W>0]).all();c=.889;c0=np.array([(W*(a-md)*(X-r['x'])).sum(),(W*(a-md)*(Y-r['y'])).sum()])/max((W*(a-md)).sum(),1e-9)
    return (float((W*(a-md)).sum()*c) if ok else np.nan),float(sd*np.sqrt((W**2).sum()*(1+W.sum()/m.sum()))*c),float(np.hypot(*c0))
P=[]
for r in R:
    f,e,c=phot(r);P.append(dict(n=r['n'],lam=r['lam'],bw=r['bw'],mjd=r['mjd'],D=r['D'],f=f,e=e,c=c))
(O/'phot2.json').write_text(json.dumps(P))
for n,_,_ in ST:
    q=[p for p in P if p['n']==n and np.isfinite(p['f'])];print(n,len(q),end=' | ')
    for lo,hi in((.75,1.1),(1.1,1.65),(1.65,2.4),(2.4,3.2),(3.2,3.8),(3.8,4.4),(4.4,5.0)):
        z=[(p['f'],p['e']) for p in q if lo<=p['lam']<hi];print('%.1f-%.1f: %.2f±%.2f(%d)'%(lo,hi,np.median([x[0] for x in z]),1.25*np.std([x[0] for x in z])/len(z)**.5,len(z)) if z else '-',end=' ')
    print('Versatz px %.2f'%np.median([p['c'] for p in q]))
