from pathlib import Path
import numpy as np,math,csv,hashlib,sys,os,urllib.request
from scipy.optimize import least_squares
from collections import Counter
root=Path(__file__).resolve().parent
cache=Path(os.environ.get('FITS_CACHE',str(root/'fits')))
def read(name):
 with (root/name).open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def write(name,rows):
 with (root/name).open('w',encoding='utf-8',newline='') as f:
  w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def image(r,band):
 url=f"https://alasky.cds.unistra.fr/hips-image-services/hips2fits?hips=CDS%2FP%2FALLWISE%2FW{band}&width=96&height=96&fov=0.02666667&projection=TAN&coordsys=icrs&ra={r['ra']}&dec={r['dec']}&format=fits"
 p=cache/(r['source_id']+'_'+str(band)+'.fits')
 if not p.exists() and '--fetch' in sys.argv:
  import time
  cache.mkdir(exist_ok=True)
  with urllib.request.urlopen(url,timeout=60) as f:d=f.read()
  assert hashlib.sha256(d).hexdigest()==r['sha'+str(band)]
  p.write_bytes(d);time.sleep(.6)
 d=p.read_bytes()
 assert hashlib.sha256(d).hexdigest()==r['sha'+str(band)]
 a=np.frombuffer(d,dtype='>f4',count=96*96,offset=2880).reshape(96,96).astype(float)
 assert np.isfinite(a).all()
 return a-np.median(a[(radius>=20)&(radius<=32)])
y,x=np.indices((96,96))-47
x=-x
radius=np.hypot(x,y)
def fit(a,band,rad=18,limit=10):
    s=3 if band==1 else 6
    m=radius<=(9 if band==1 else rad)
    u,v=x[m],y[m]
    z=a[m]/np.nanmax(a[radius<=5])
    def residual(p):
        h,k,w,t,c,g,j=p
        return z-(t*np.exp(-((u-h)**2+(v-k)**2)/(2*w*w))+c+u*g+v*j)
    r=least_squares(residual,[0,0,s,1,0,0,0],bounds=([-limit,-limit,s*.45,0,-5,-1,-1],[limit,limit,s*2,5,5,1,1]),loss='soft_l1',f_scale=.1)
    assert r.success
    return complex(*r.x[:2]),2.35482*r.x[2],np.any(r.active_mask)
def centroid(a,rad,bg):
    m=radius<=rad
    t=a[m]-np.median(a[(radius>=bg)&(radius<=bg+10)])
    return np.sum((x[m]+1j*y[m])*t)/t.sum() if t.sum()>0 else np.nan+1j*np.nan
def kernel(dx,dy):
 r2=dx**2+dy**2
 g=np.exp(-r2/(2*6.7**2))
 mask=r2<=19**2
 a=(g-g[mask].mean())*mask
 a/=np.sum(a*g)
 u=(dx+1j*dy)*(g-(dx**2*g*mask).sum()/(dx**2*mask).sum())*mask
 u/=np.sum(u.real*dx*g)/6.7**2
 return a,u
p,q=kernel(x,y)
blank=[]
for ang in np.arange(16)*np.pi/8:
 dx,dy=np.rint(28*np.array([np.cos(ang),np.sin(ang)]))
 blank.append(kernel(x-dx,y-dy)[1])
blank=np.array(blank).reshape(16,-1)
def measure(case,sim=None):
 z,a,u,n,bad=case
 if sim is not None:z=sim
 amp=np.sum(a*z)
 delta=abs(np.sum(u*z))
 sigma=np.hypot(n,.35*max(0,amp))
 return delta/max(1e-12,sigma),delta/amp if amp>0 else None,n/amp if amp>0 else None,not bad and amp>0 and n/amp<5

def features(r):return np.array([float(r['mag'])/.25,float(r['err'])/.035,float(r['beta'])/15,float(r['b'])/25])
def test(r):
 k=r['source_id']
 a=image(r,1);z=image(r,4)
 h,_,bad=fit(a,1)
 aa,uu=kernel(x-h.real,y-h.imag)
 ref=[centroid(a,8,u) for u in (20,26,32)]
 fp,wp,cp=np.percentile(metrics[np.argsort(np.linalg.norm(feats-features(r),axis=1))[:40]],95,axis=0)
 def check(sim,d,i):
  n=np.median(abs(blank@sim.ravel()))/np.sqrt(2*np.log(2))
  score,_,_,valid=measure((sim,aa,uu,n,bad))
  core=int(score>2.541440495142383) if valid else -1
  good=[]
  for rad in (14,18,22,26):
   try:
    if sim[radius<=5].max()<=0:raise ValueError()
    p,q,bound=fit(sim,4,rad,20)
    good.append(None if bad or bound else (p,q))
   except (ValueError,RuntimeError,AssertionError):good.append(None)
  v=np.array([centroid(sim,t,u)-ref[j] for t in (8,12,16) for j,u in enumerate((20,26,32))])
  legacy=-1
  if good[1] and good.count(None)<=1 and np.isfinite(v).all():
   p,q=good[1]
   legacy=int(abs(p-h)>fp or q>wp or abs(complex(np.median(v.real),np.median(v.imag)))>cp)
  combined=1 if 1 in (legacy,core) else min(core,legacy)
  return dict(gaia=k,arcsec=d,orientation=i,legacy=legacy,core=core,combined=combined,score=score),good[1]
 base,pair=check(z,0,-1)
 rows=[base]
 if base['combined']==0:
  c,w=pair
  def g(p):return np.exp(-.5*((x-p.real)**2+(y-p.imag)**2)/(w/2.35482)**2)
  m=radius<=18
  amp=np.linalg.lstsq(np.c_[g(c)[m],np.ones(m.sum()),x[m],y[m]],z[m],rcond=None)[0][0]
  assert amp>0
  phase=np.random.default_rng(int(k)).random()
  for d in (3,5):
   for j in range(8):
    sim=z+.5*amp*(g(c+d*np.exp(2j*np.pi*(phase+j/8)))-g(c))
    rows.append(check(sim,d,j)[0])
 return rows
controls=read('reference.csv')
feats=np.array([features(r) for r in controls])
metrics=np.array([[float(r[key]) for key in ['Fit','FWHM','Schwerpunkt']] for r in controls])
stars=read('sample.csv')
assert len(stars)==160 and len(controls)==140
assert len({r['source_id'] for r in stars+controls})==300
if __name__=='__main__':
 from concurrent.futures import ProcessPoolExecutor
 with ProcessPoolExecutor(1 if '--fetch' in sys.argv else 3) as pool:
  rows=[r for group in pool.map(test,stars) for r in group]
 write('validation.csv',rows)
 for d in [0,3,5]:
  a=[r for r in rows if r['arcsec']==d]
  print(d,len(a),*[dict(Counter(r[k] for r in a)) for k in ('legacy','core','combined')])
