import requests,csv,io,numpy as np
t=requests.get('https://vizier.cfa.harvard.edu/viz-bin/asu-tsv',params={'-source':'J/AJ/150/95/stars','-out':'Name,RAJ2000,DEJ2000,Apeak,OName','-out.max':'400'},timeout=40).text
L=[l.split('\t') for l in t.splitlines() if l.startswith('J03')];print('YSO-Liste',len(L));L=L[:275]
R=[]
def q(part):
    w=' or '.join(f"(ra between {float(x[1])-.0004:.5f} and {float(x[1])+.0004:.5f} and dec between {float(x[2])-.00035:.5f} and {float(x[2])+.00035:.5f})" for x in part)
    r=requests.post('https://gea.esac.esa.int/tap-server/tap/sync',data=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=f"select source_id,ra,dec,parallax,parallax_error,pmra,pmdec,radial_velocity from gaiadr3.gaia_source where ({w}) and parallax_error<0.15 and ruwe<1.4"),timeout=50);return list(csv.DictReader(io.StringIO(r.text)))
for i in range(0,len(L),70):R+=q(L[i:i+70])
f=lambda x:float(x) if x else np.nan
a=np.array([[f(r[k]) for k in('parallax','pmra','pmdec','radial_velocity')] for r in R]);k=(a[:,0]>2.2)&(a[:,0]<4);b=a[k];print('mit Gaia',len(a),'davon 250-450 pc',k.sum())
md=np.nanmedian(b,0);sd=1.4826*np.nanmedian(abs(b-md),0);print('Median plx,pmra,pmdec,rv',md.round(2),'Streuung',sd.round(2),'RV-Zahl',np.isfinite(b[:,3]).sum())
z=np.array([2.765,20.329,-8.103,43.38]);kk=4.74/2.765;d=z-md;vt=kk*np.hypot(d[1],d[2]);print('Ziel minus Median km/s: tangential %.1f, radial %.1f, gesamt %.1f'%(vt,d[3],np.hypot(vt,d[3])))
s=kk*np.hypot(b[:,1]-md[1],b[:,2]-md[2]);print('Anteil Kandidaten mit gleich grosser Abweichung',(s>=vt).mean().round(3),'90%-Grenze km/s',np.nanpercentile(s,90).round(1))
