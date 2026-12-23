"""Ueberschussspektrum von J032557: Sternlicht aus Kontrollsternen (Temperatur- und Roetungskorrektur aus 0,8-2,3 um), Gegenprobe an jedem Kontrollstern."""
import os;ZIEL=os.environ.get('SPX_ZIEL','J032557');FW3,FW3E,FW4,FW4E,TT=dict(J032557=(19.5,.8,16.4,1.7,(260,316,350,400)),J022422=(2.45,.2,7.4,1.3,(145,180,230,300)))[ZIEL]
import json,numpy as np
from pathlib import Path
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
O=Path(ZIEL+'/SPHEREx');P=[p for p in json.loads((O/'phot.json').read_text())+(json.loads((O/'phot2.json').read_text()) if (O/'phot2.json').exists() else []) if np.isfinite(p['f']) and p['f']>0];N=list(dict.fromkeys(p['n'] for p in P))
BB=lambda l,T:1/(l**3*np.expm1(14387.77/l/T))
S={}
for n in N:
    q=[p for p in P if p['n']==n];l,f,e,m=(np.array([p[k] for p in q]) for k in('lam','f','e','mjd'));k=(e<.25*f)&(l<5.01);l,f,e,m=l[k],f[k],np.hypot(e[k],.015*f[k]),m[k];S[n]=(l,f,e,m)
g=np.log(BB(np.array([1.]),5801)/BB(np.array([1.]),5800))
VAR={'eine Form 1/l, <2,35':(1.0,2.35),'eine Form 1/l^1,7, <2,35':(1.7,2.35),'eine Form 1/l, <3,0':(1.0,3.0),'eine Form 1/l^1,7, <3,0':(1.7,3.0)}
def run(n,v):
    """ln(F/Modell) des Sterns n; Vorlage = laufender Median der uebrigen Kontrollen, eine Konstante + ein Formparameter."""
    ex,cut=v;C=[c for c in N if c not in(n,'Ziel')];R=[(S[c][0],np.log(S[c][1]/BB(S[c][0],5600.))) for c in C];grid=np.r_[np.arange(.76,2.4,.03),np.arange(2.4,5.02,.06)];T=np.zeros(grid.size)
    D=lambda l:np.c_[np.ones(l.size),l**-ex]
    def fitc(l,r):
        y=r-np.interp(l,grid,T);w=l<cut
        for _ in range(6):
            p=np.linalg.lstsq(D(l)[w],y[w],rcond=None)[0];z=y-D(l)@p;s=1.4826*np.median(abs(z[w]));w=(l<cut)&(abs(z)<3*s)
        return p
    for _ in range(8):
        co=[fitc(l,r) for l,r in R];A=np.concatenate([l for l,_ in R]);Z=np.concatenate([r-D(l)@p for (l,r),p in zip(R,co)])
        T=np.array([np.median(Z[abs(np.log(A/x))<.025]) if (abs(np.log(A/x))<.025).sum()>4 else np.nan for x in grid]);k=np.isfinite(T);T=np.interp(grid,grid[k],T[k])
    l,f,e,m=S[n];p=fitc(l,np.log(f/BB(l,5600.)));return l,f,e,m,BB(l,5600.)*np.exp(np.interp(l,grid,T)+D(l)@p)
B=[(.8,1.2),(1.2,1.7),(1.7,2.35),(2.4,3.0),(3.0,3.5),(3.5,3.82),(3.82,4.1),(4.1,4.42),(4.42,4.7),(4.7,5.01)];E_={}
def rest(n,v):
    l,f,e,m,mod=run(n,v);k=(l>3.8)&(abs(f/mod-1)<.6);return np.median((f/mod-1)[k])
Q={k:np.std([rest(n,v) for n in N if n!='Ziel'],ddof=1) for k,v in VAR.items()};V=VAR[min(Q,key=Q.get)];print('Streuung der Kontrollen >3,8 um je Variante',{k:round(x,3) for k,x in Q.items()},'-> gewaehlt',min(Q,key=Q.get));print('Ziel je Variante',{k:round(rest('Ziel',v),3) for k,v in VAR.items()})
for n in ['Ziel']+[x for x in N if x!='Ziel']:
    l,f,e,m,mod=run(n,V);o=[]
    for a,b in B:
        k=(l>=a)&(l<b);x=(f/mod-1)[k]
        if k.sum()<2:o.append((np.nan,np.nan,0));continue
        md=np.median(x);sd=1.4826*np.median(abs(x-md));q=abs(x-md)<3.5*max(sd,.01);o.append((x[q].mean(),max(x[q].std(ddof=1) if q.sum()>1 else .05,.01)/q.sum()**.5,q.sum()))
    E_[n]=np.array(o);print(f'{n[:8]:9s}',' '.join('%+.3f±%.3f'%(a,b) for a,b,_ in o))
K=np.array([E_[n][:,0] for n in E_ if n!='Ziel']);sy=np.nanstd(K,0,ddof=1);print('Mitte um',' '.join('%.2f     '%((a+b)/2) for a,b in B));print('Streuung Kontrollen',sy.round(3),'Mittel',np.nanmean(K,0).round(3))
z=E_['Ziel'];er=np.hypot(z[:,1],sy);print('Signifikanz Ziel',(z[:,0]/er).round(1))
l,f,e,m,mod=run('Ziel',V);c=np.array([(a+b)/2 for a,b in B]);Fm=np.array([np.median(mod[(l>=a)&(l<b)]) for a,b in B]);X=z[:,0]*Fm;XE=er*Fm
print('Ueberschuss mJy',X[3:].round(2),'+-',XE[3:].round(2),'| erwartet aus W2: 0,70 mJy bei 4,6 um')
k=slice(3,None);res=[]
for T in range(150,1500,10):
    b=BB(c[k],T);b=b/b.max();a=(b*X[k]/XE[k]**2).sum()/(b*b/XE[k]**2).sum();res.append((((X[k]-a*b)**2/XE[k]**2).sum(),T,a))
res=np.array(res);j=res[:,0].argmin();ok=res[res[:,0]<res[j,0]+1,1];print('Schwarzkoerper nur SPHEREx: T',res[j,1],'chi2 %.1f/5'%res[j,0],'68%',ok.min(),'-',ok.max(),'ohne Ueberschuss chi2 %.1f'%((X[k]/XE[k])**2).sum())
b=lambda l,T:BB(np.atleast_1d(np.array(l,float)),T);A3=FW3
for T in TT:p=b(c[k],T)/b(12.,T)*A3;print(f'  Vorhersage aus W3 mit {T} K:',p.round(2),'chi2 %.1f'%(((X[k]-p)**2/XE[k]**2).sum()))
q=l>3.82;y=(f/mod-1);w=[q&(m<60960)&(abs(y)<.6),q&(m>60960)&(abs(y)<.6)];print('Epochen Aug 2025 / Feb 2026 Ueberschuss >3,8 um',[('%.3f'%y[i].mean(),'%.3f'%(y[i].std()/i.sum()**.5),i.sum(),'%.2f um'%l[i].mean()) for i in w])
if 1:fig,ax=plt.subplots(1,2,figsize=(13,4.6));kk=abs(f/mod-1)<.5;ax[0].errorbar(l[kk],f[kk],e[kk],fmt='.',c='#1b6',ms=5,label='SPHEREx '+ZIEL);i=np.argsort(l);ax[0].plot(l[i],mod[i],'k-',lw=1,label='nur Stern (aus Vergleichssternen)');ax[0].set(xlabel='Wellenlänge µm',ylabel='Fluss mJy',yscale='log');ax[0].legend()
for n in E_:
    if n!='Ziel':ax[1].plot(c,100*E_[n][:,0],'-',c='0.75',lw=1)
ax[1].plot([],[],c='0.75',label='Vergleichssterne');ax[1].errorbar(c,100*z[:,0],100*er,fmt='o',c='#c30',label=ZIEL);ax[1].axhline(0,c='k',lw=.6);ax[1].set(xlabel='Wellenlänge µm',ylabel='Überschuss gegen Sternmodell %');ax[1].legend();plt.tight_layout();plt.savefig(O/'spektrum.png',dpi=80)
# Fehler gemeinsam aus den Kontrollen (Kovarianz, geschrumpft), damit benachbarte Baender nicht als unabhaengig zaehlen
if __name__=='__main__':
    U=np.array([E_[n][3:,0] for n in E_ if n!='Ziel']);U=U[np.isfinite(U).all(1)];C=np.cov(U.T);C=.8*C+.2*np.diag(np.diag(C))+np.diag(z[3:,1]**2);nk=len(U);p_=7;ha=(nk-p_-2)/(nk-1);I=np.linalg.inv(C)*ha;x=z[3:,0];M=Fm[3:]
    print('\ngemeinsame Fehler, Kontrollen',nk,'chi2 ohne Ueberschuss %.1f/7'%(x@I@x));G=[]
    for T in range(150,1500,10):
        t=BB(c[3:],T)/BB(np.array([4.6]),T)/M;a=(t@I@x)/(t@I@t);G.append((((x-a*t)@I@(x-a*t)),T,a,(t@I@t)**-.5))
    G=np.array(G);j=G[:,0].argmin();o=G[G[:,0]<G[j,0]+1,1];o2=G[G[:,0]<G[j,0]+4,1];print('T %.0f chi2 %.1f/5, F(4,6um) %.2f+-%.2f mJy, 68%% %d-%d, 95%% %d-%d'%(G[j,1],G[j,0],G[j,2],G[j,3],o.min(),o.max(),o2.min(),o2.max()))
    for T in TT:
        t=BB(c[3:],T)/BB(np.array([12.]),T)*A3/M;print('  Vorhersage aus W3',T,'K: chi2 %.1f/7'%((x-t)@I@(x-t)));
    w=[]
    for n in E_:
        y=E_[n][4:,0]
        w.append((np.nanmean(y),n[:9]))
    print('mittlerer Ueberschuss 3-5 um, Rang',[(b,round(a,3)) for a,b in sorted(w,reverse=True)[:4]],'von',len(w))
    # zwei Temperaturen: SPHEREx + W3 + W4
    Y=np.r_[X[3:],FW3,FW4];YE=np.r_[XE[3:],FW3E,FW4E];LL=np.r_[c[3:],11.56,22.09];best=[]
    for T1 in range(400,1500,50):
        for T2 in range(120,360,10):
            A=np.c_[BB(LL,T1)/BB(np.array([4.6]),T1),BB(LL,T2)/BB(np.array([12.]),T2)];q=np.linalg.lstsq(A/YE[:,None],Y/YE,rcond=None)[0]
            if (q>=0).all():best.append((((Y-A@q)**2/YE**2).sum(),T1,T2,*q))
    best=np.array(best);j=best[:,0].argmin();k=best[:,0]<best[j,0]+2.3;Lf=lambda T,F,l0:F/BB(np.array([l0]),T)[0]*(T/14387.77)**4*np.pi**4/15
    print('zwei Temperaturen chi2 %.1f T %d + %d K'%tuple(best[j,:3]),'Bereich',best[k,1].min(),best[k,1].max(),'|',best[k,2].min(),best[k,2].max(),'Leuchtkraftanteil heiss %.2f'%(Lf(best[j,1],best[j,3],4.6)/(Lf(best[j,1],best[j,3],4.6)+Lf(best[j,2],best[j,4],12.))))
