"""Checks that the PAH band appears at the expected wavelength."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import numpy as np,pandas as pd
Z=np.load('spectra.npz');m=pd.read_csv('spectra.csv').merge(pd.read_csv('sample.csv'),on='ztfname');lam,bw=Z['lam'],Z['bw'];F,E=Z['F'],Z['E']
i=np.arange(50,66); b=(m.source=='z_gal')&m.g_mass.between(9.5,11)&(m.g_restframe_gz<1.0)&(F[:,47]/E[:,47]>20); print(b.sum())
def T(off,z,larg):
    s=np.hypot(bw*larg/2.355,.045*(1+z)/2.355); s2=np.hypot(bw*larg/2.355,.05*(1+z)/2.355); g=lambda m0,s:np.exp(-.5*((lam-off-m0*(1+z))/s)**2)/s
    return g(3.29,s)+.2*g(3.40,s2)
for larg in(.7,1,1.4):
    out=[]
    for off in np.arange(-.2,.21,.02):
        ch=0
        for k in np.where(b)[0]:
            z=m.redshift[k];X=np.c_[np.ones(16),lam[i]-3.1,(lam[i]-3.1)**2,T(off,z,larg)[i]];w=1/E[k,i];g=np.isfinite(F[k,i]);s=np.linalg.lstsq(X[g]*w[g,None],F[k,i][g]*w[g],rcond=None)[0];ch+=np.minimum((((F[k,i]-X@s)*w)[g])**2,50).sum()
        out.append(ch)
    print(larg,dict(zip(np.arange(-.2,.21,.02).round(2).tolist(),(np.array(out)-min(out)).round(0).tolist())),min(out)/b.sum()/12)
R=[]
for k in np.where(b)[0]:
    p=np.polyfit(lam[i][[0,1,2,3,4,5,6,15]],F[k,i][[0,1,2,3,4,5,6,15]],2);R.append((F[k,i]/np.polyval(p,lam[i])))
for lo,hi in((.02,.035),(.035,.045),(.045,.06)):
    q=m.redshift[b].between(lo,hi).values;print(lo,hi,q.sum(),'PAH esperado',round(3.29*(1+m.redshift[b][q].median()),3));print(np.c_[lam[i],np.nanmedian(np.array(R)[q],0)].T.round(3))
