"""Turns the spectra into P1 (PAH width), P2 (PAH per mass), P3 (colour 1.6/0.9 um), P4 (colour 3.3/2.2 um) and a control.
usage: s5_measures.py SPECTRA_PREFIX SAMPLE.csv OUTPUT.csv"""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import sys,numpy as np,pandas as pd
from astropy.cosmology import FlatLambdaCDM
cos=FlatLambdaCDM(70,.3); Z=np.load(sys.argv[1]+'.npz'); m=pd.read_csv(sys.argv[1]+'.csv').merge(pd.read_csv(sys.argv[2]),on='ztfname',how='left'); lam,bw=Z['lam'],Z['bw']; PISO=.03
i=np.arange(50,66); L=lam[i]
def T(z):
    f=lambda m0,w:np.exp(-.5*((L-m0*(1+z))/np.hypot(bw[i]/2.355,w*(1+z)/2.355))**2)*w*(1+z)/np.hypot(bw[i],w*(1+z))   # altura media no canal, pico 1
    return f(3.29,.045)+.2*f(3.40,.05)
def media(F,E,z,a,b):
    w=lam/(1+z); q=(w>a)&(w<b)&np.isfinite(F); e=np.hypot(E[q],PISO*np.abs(F[q])); p=1/E[q]**2 if q.any() else 0; 
    return (np.sum(F[q]*p)/np.sum(p),np.sqrt(np.sum((p*e)**2))/np.sum(p)) if q.sum()>1 else (np.nan,np.nan)
def tudo(F,E,z):
    q=np.isfinite(F[i]); c0=np.nanmedian(F[i]); e=np.hypot(E[i],PISO*max(c0,0)); x=(L/(1+z)-3.1); X=np.c_[np.ones(16),x,x*x,T(z)][q]; w=1/e[q]
    for _ in range(3):
        C=np.linalg.pinv((X*w[:,None]).T@(X*w[:,None])); s=C@((X*w[:,None]).T@(F[i][q]*w)); r=(F[i][q]-X@s)*w; w=np.where(np.abs(r)>4,w*4/np.abs(r).clip(4),w)
    ct=s[0]+s[1]*.19+s[2]*.19**2; area=s[3]*1.0645*.045*1.22; ea=np.sqrt(C[3,3])*1.0645*.045*1.22
    H,eH=media(F,E,z,1.5,1.72); Y,eY=media(F,E,z,.8,.98); K,eK=media(F,E,z,2.05,2.3); W,eW=ct,np.sqrt(C[0,0]+.19**2*C[1,1]+.38*C[0,1]); 
    return dict(ct=ct,pah=area,epah=ea,EW=area/ct,eEW=ea/abs(ct)*np.sqrt(1+(area/ct/.1)**2),chi=float((r**2).sum()/(q.sum()-4)),H=H,snH=H/eH,P3=2.5*np.log10(H/Y) if H>0 and Y>0 else np.nan,eP3=1.086*np.hypot(eH/H,eY/Y),P4=2.5*np.log10(W/K) if W>0 and K>0 else np.nan,eP4=1.086*np.hypot(eW/W,eK/K))
o=[]
for k in range(len(m)):
    z=m.redshift[k]; a=tudo(Z['F'][k],Z['E'][k],z); l=tudo(Z['L'][k],Z['LE'][k],z); D=cos.luminosity_distance(z).value*3.0857e24
    a['LH']=np.log10(max(a['H'],1e-4)*1e-26*D**2*4*np.pi*1.86e14/3.828e33); a['LPAH']=a['pah']*1e-26*4*np.pi*D**2*2.998e14/(3.29*(1+z))**2/3.828e33   # erg/s -> Lsol
    a['P2lin']=a['LPAH']/10**m.g_mass[k] if 'g_mass' in m else np.nan; a['P2h']=a['LPAH']/10**a['LH']; a['estrela']=m.estrela[k]/max(a['H'],1e-4)
    o.append({**a,**{'l_'+q:v for q,v in l.items() if q in('EW','eEW','P3','eP3','P4','eP4','snH')}})
d=pd.concat([m[['ztfname','r_px','kpc_px','sn_px','borda','nbg','sobra']],pd.DataFrame(o)],axis=1); d.to_csv(sys.argv[3],index=False)
print(len(d)); print(d[['EW','eEW','P3','eP3','P4','eP4','snH','LH','P2lin','chi','estrela','l_EW','l_eEW']].describe().round(4).to_string())
