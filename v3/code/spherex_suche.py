"""SPHEREx-DR1-Aufnahmen finden, die einen Ort enthalten (oeffentlicher S3-Spiegel, nur Kopfdaten). Aufruf: spherex_suche.py ra dec Ordner"""
import requests,re,sys,json,time,numpy as np
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
B='https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/';s=requests.Session();s.mount('https://',requests.adapters.HTTPAdapter(pool_maxsize=40,max_retries=2))
def ls(p,d='/'):
    A,F,tok=[],[],None
    while True:
        r=s.get(B,params={k:v for k,v in {'list-type':2,'prefix':p,'delimiter':d,'continuation-token':tok}.items() if v},timeout=25).text
        A+=re.findall(r'<CommonPrefixes><Prefix>(.*?)</Prefix>',r);F+=re.findall(r'<Key>(.*?)</Key>',r);m=re.search(r'<NextContinuationToken>(.*?)</Next',r)
        if not m:return A,F
        tok=m[1]
def head(k):
    try:h=s.get(B+k,headers={'Range':'bytes=2880-20159'},timeout=25).content.decode('ascii','replace')
    except Exception:return k,None
    H={}
    for i in range(0,len(h)-79,80):
        c=h[i:i+80]
        if c[8]=='=':H.setdefault(c[:8].strip(),c[10:].split('/')[0].strip(" '"))
        if c[:4]=='END ':H['_end']=i+80;break
    return k,H
def pix(H,ra,de):
    a,d,a0,d0=map(np.radians,(ra,de,float(H['CRVAL1']),float(H['CRVAL2'])));c=np.sin(d0)*np.sin(d)+np.cos(d0)*np.cos(d)*np.cos(a-a0)
    if c<=0:return None
    x=np.degrees(np.cos(d)*np.sin(a-a0)/c);y=np.degrees((np.cos(d0)*np.sin(d)-np.sin(d0)*np.cos(d)*np.cos(a-a0))/c)
    u,v=np.linalg.solve([[float(H['PC1_1']),float(H['PC1_2'])],[float(H['PC2_1']),float(H['PC2_2'])]],[x,y]);f=[u,v]
    for _ in range(6):   # SIP: u'=u+f(u,v)
        q=[sum(float(H.get(f'{n}_{i}_{j}',0))*f[0]**i*f[1]**j for i in range(4) for j in range(4)) for n in 'AB'];f=[u-q[0],v-q[1]]
    return f[0]+float(H['CRPIX1'])-1,f[1]+float(H['CRPIX2'])-1,np.degrees(np.arccos(c))
if __name__=='__main__':
    ra,de,O=float(sys.argv[1]),float(sys.argv[2]),Path(sys.argv[3]);t0=time.time()
    e=np.radians(23.439);a,d=np.radians([ra,de]);lam=np.degrees(np.arctan2(np.sin(a)*np.cos(e)+np.tan(d)*np.sin(e),np.cos(a)))%360;print('ekl. Laenge %.1f Breite %.1f'%(lam,np.degrees(np.arcsin(np.sin(d)*np.cos(e)-np.cos(d)*np.sin(e)*np.sin(a)))))
    W=[x for x in ls('dr1/level2/')[0]];import datetime as D
    def sun(w):
        m=re.search(r'(\d{4})W(\d\d)_(\d)',w);dt=D.date.fromisocalendar(int(m[1]),int(m[2]),1 if m[3]=='1' else 4);return ((dt-D.date(2025,3,20)).days/365.25*360)%360
    W=[w for w in W if min(abs((sun(w)-lam-z+180)%360-180) for z in(90,270))<9];print(W)
    L={}
    def files(w):return sum((ls(p+'4/')[1] for p in ls(w)[0]),[])
    with ThreadPoolExecutor(12) as P:F=sum(P.map(files,W),[])
    G={}
    for k in F:G.setdefault(re.search(r'level2_(\w+?_\w+?_\d{4})_',k)[1],[]).append(k)
    print('Aufnahmen D4',len(F),'Felder',len(G),round(time.time()-t0),'s',flush=True)
    with ThreadPoolExecutor(36) as P:R=list(P.map(head,[v[0] for v in G.values()]))
    near=[]
    for g,(k,H) in zip(G,R):
        if H and 'CRVAL1' in H:
            p=pix(H,ra,de)
            if p and p[2]<11:near.append(g)
    print('nahe Felder',len(near),round(time.time()-t0),'s',flush=True);(O/'nah.json').write_text(json.dumps({g:G[g] for g in near}))
