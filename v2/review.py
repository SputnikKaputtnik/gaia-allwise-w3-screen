"""Descriptive post-validation sensitivity analysis. No change to frozen labels."""
from validate import read,write,stars,np,fit,kernel,x,y,image,measure
records=[]
for alert in read('extra_alerts.csv'):
 k=alert['gaia']
 r=next(s for s in stars if s['source_id']==k)
 a,z=image(r,1),image(r,4)
 h,_,bad=fit(a,1)
 aa,uu=kernel(x-h.real,y-h.imag)
 scores=[]
 for radius in (24,28,32):
  for phase in (0,1/3,2/3):
   sky=[]
   for theta in (np.arange(16)+phase)*np.pi/8:
    dx,dy=np.rint(radius*np.array([np.cos(theta),np.sin(theta)]))
    sky.append(abs(np.sum(kernel(x-dx,y-dy)[1]*z)))
   n=np.median(sky)/np.sqrt(2*np.log(2))
   s,_,_,valid=measure((z,aa,uu,n,bad))
   scores.append(s if valid else np.nan)
 assert abs(scores[3]-float(alert['score']))<1e-6
 shifts=[]
 for rad in (14,18,22,26):
  p,w,bound=fit(z,4,rad,20)
  if not bound:shifts.append(p-h)
 offsets=np.abs(shifts)
 direction=np.sum(uu*z)
 matched=sum(abs(np.angle(d/direction,deg=True))<=30 for d in shifts)
 count=sum(s>2.541440495142383 for s in scores)
 row=dict(gaia=k,allwise=r['wise'],original=float(alert['score']),valid=int(np.isfinite(scores).sum()),alerts=count,minimum=np.nanmin(scores),maximum=np.nanmax(scores),usable_fits=len(shifts),min_offset_arcsec=min(offsets,default=''),max_offset_arcsec=max(offsets,default=''),direction_matches=matched)
 records.append(row)
 print(r['wise'],count,row['valid'],len(shifts),matched,np.round(offsets,2))
assert len(records)==6
write('review.csv',records)
