"""Base model of the distances (without SPHEREx): mB, x1 and c from ZTF DR2, mass and local colour."""
import numpy as np,pandas as pd,astropy.units as u
from astropy.coordinates import SkyCoord
from astropy.cosmology import FlatLambdaCDM
from scipy.optimize import minimize_scalar
cos=FlatLambdaCDM(70,.3)
def zcmb(z,ra,dec):
    ap=SkyCoord(167.942*u.deg,-6.944*u.deg); v=369.82*np.cos(ap.separation(SkyCoord(np.asarray(ra)*u.deg,np.asarray(dec)*u.deg)).rad)/299792.458
    return (1+z)*(1+v)-1
def prepara(d,vp=300.):
    d=d.copy(); z=zcmb(d.redshift.values,d.ra.values,d.dec.values); d['zc']=z; mu=cos.distmod(z).value+5*np.log10((1+d.redshift.values)/(1+z)); mB=-2.5*np.log10(d.x0)+10.5
    k=-1.0857/d.x0; A,B=.15,3.0; s=A*A*d.x1_err**2+B*B*d.c_err**2+(1.0857*d.x0_err/d.x0)**2+2*A*k*d.cov_x0_x1-2*B*k*d.cov_x0_c-2*A*B*d.cov_x1_c
    d['y']=mB-mu; ez=np.maximum(d.redshift_err.fillna(0),1e-5); d['V']=np.maximum(s,.03**2)+(2.1715/z*np.hypot(ez,vp/299792.458))**2; return d
def Xbase(d,massa=True,local=True):
    x=d.x1.values+.5; C=[np.ones(len(d)),np.minimum(x,0),np.maximum(x,0),d.c.values]
    if massa: C+=[(d.g_mass.values>10)*1.,d.g_mass.values-10]
    if local: C+=[(d.l_restframe_gz.values>1)*1.,d.l_restframe_gz.values-1]
    return np.array(C).T
def fit(X,y,V,s2): w=1/np.sqrt(V+s2); C=np.linalg.pinv((X*w[:,None]).T@(X*w[:,None])); b=C@((X*w[:,None]).T@(y*w)); return b,C,float((((y-X@b)*w)**2).sum())
def sint(X,y,V):
    f=lambda ls:(lambda r:r[2]+np.log(V+np.exp(2*ls)).sum())(fit(X,y,V,np.exp(2*ls)))
    return np.exp(2*minimize_scalar(f,bounds=(np.log(.01),np.log(.5)),method='bounded').x)
def limpa(d,X):
    """tira pontos a mais de 4 sigma do modelo base, repetindo"""
    k=np.ones(len(d),bool)
    for _ in range(10):
        s2=sint(X[k],d.y.values[k],d.V.values[k]); b,_c,_=fit(X[k],d.y.values[k],d.V.values[k],s2); n=np.abs(d.y.values-X@b)<4*np.sqrt(d.V.values+s2)
        if (n==k).all(): break
        k=n
    return k,s2
if __name__=='__main__':
    import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','data'))
    d=prepara(pd.read_csv('sample.csv')); d=d[d.grupo=='discovery']
    for nome,m,l in(('so x1,c',0,0),('+massa',1,0),('+massa+cor local',1,1)):
        X=Xbase(d,m,l); k,s2=limpa(d,X); b,C,ch=fit(X[k],d.y[k].values,d.V[k].values,s2); r=d.y[k]-X[k]@b
        print(nome,k.sum(),'sint',round(s2**.5,4),'std',round(r.std(),4),'nmad',round(1.4826*np.median(abs(r-r.median())),4),b.round(3),np.sqrt(np.diag(C)).round(3))
