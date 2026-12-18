from audit import read
import numpy as np
from scipy.stats import chi2
vis=read('visits')
def scan(group):
 if len(group)<8:return None
 t=np.array([float(r['mjd']) for r in group])*2*np.pi/365.25
 season=np.cos(t-np.angle(np.exp(2j*t).mean())/2)>0
 found=[];ranges=[]
 for j in ('1','2'):
  y=np.array([float(r['w'+j]) for r in group])
  w=np.array([float(r['e'+j]) for r in group])**-2
  for s in np.unique(season):
   m=season==s
   y[m]-=np.average(y[m],weights=w[m])
  p=chi2.sf(sum(y*y*w),len(y)-len(np.unique(season)))
  width=np.ptp(np.percentile(y,[10,90]))
  ranges.append(round(100*np.expm1(.4*np.log(10)*width),2))
  if p<.05/36 and width>=.05:found.append('W'+j)
 return set(found),ranges
for row in read('variability'):
 a,b=[scan([r for r in vis if r['gaia']==row['gaia'] and r['filter']==q]) for q in ('standard','strict')]
 for u,prefix in [(a,''),(b,'strict_')]:
  if u:assert u[1]==[float(row[prefix+k+'_pct']) for k in ('w1','w2')]
 status='insufficient' if not a or not b else '+'.join(sorted(a[0]&b[0])) or ('review' if a[0]|b[0] else 'no_alert')
 assert status==row['result']
 print(row['allwise'],status)
# Optical sensitivity check for J215013 at a fixed period in years.
for band in 'gri':
 t,y=np.array([[float(r['mjd']),float(r['relative_mag'])] for r in read('ztf_months') if r['band']==band]).T
 t=(t-58000)/365.25
 X=np.c_[np.ones(len(t)),np.cos(2*np.pi*t),np.sin(2*np.pi*t),t]
 R=np.eye(len(t))-X@np.linalg.pinv(X)
 H=R@np.c_[np.cos(2*np.pi*t/4.985),np.sin(2*np.pi*t/4.985)]
 print(band,'semi-amplitude (mag)',np.linalg.norm(np.linalg.lstsq(H,R@y,rcond=None)[0]))
