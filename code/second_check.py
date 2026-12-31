"""Second check, written separately: robust fit, series expansion for the distances, bootstrap errors, random forest."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import pandas as pd,numpy as np
from scipy.optimize import least_squares
from sklearn.ensemble import RandomForestRegressor as RF
from sklearn.model_selection import cross_val_predict,KFold
d=pd.read_csv('sample.csv').merge(pd.read_csv('measures.csv'),on='ztfname'); ra,de=np.radians(d.ra),np.radians(d.dec)
rc,dc=np.radians(167.942),np.radians(-6.944); cs=np.sin(de)*np.sin(dc)+np.cos(de)*np.cos(dc)*np.cos(ra-rc); z=(1+d.redshift)*(1+369.82/299792.458*cs)-1
q0=-.55; DL=299792.458*z/70*(1+(1-q0)/2*z-(1-q0-3*q0**2+1)/6*z**2); mu=5*np.log10(DL)+25+5*np.log10((1+d.redshift)/(1+z))
d['y']=-2.5*np.log10(d.x0)+10.5-mu; d['s']=np.hypot(.13,2.1715*300/299792.458/z)
ok=(d.snH>5)&(d.borda==0)&(d.estrela<.15)&(d.eEW<.03)&d.EW.notna()&d.P3.notna()&d.P4.notna()&d.g_mass.notna()&d.l_restframe_gz.notna(); d=d[ok].copy()
F=dict(PAH=d.EW.clip(-.03,.09),PAHmassa=np.arcsinh(d.P2lin/3e-5).clip(-3,4),c16_09=d.P3.clip(*d.P3.quantile([.01,.99])),c33_22=d.P4.clip(*d.P4.quantile([.01,.99])))
Q=np.array([(v-v.mean())/v.std() for v in F.values()]).T; m=d.g_mass.values-10; g=d.l_restframe_gz.values-1; x,c=d.x1.values,d.c.values
B=np.c_[np.ones(len(d)),x,x*x,c,c*c,m>0,m,g>0,g]; y,s=d.y.values,d.s.values; rng=np.random.default_rng(4)
def aj(X,y,s): return least_squares(lambda b:(y-X@b)/s,np.linalg.lstsq(X/s[:,None],y/s,rcond=None)[0],loss='soft_l1',f_scale=1.5).x
def roda(nome,k):
    X=np.c_[B[k],Q[k]]; b=aj(X,y[k],s[k])[-4:]; n=k.sum(); K=[aj(X[i],y[k][i],s[k][i])[-4:] for i in rng.integers(0,n,(300,n))]; C=np.cov(np.array(K).T); ch=b@np.linalg.solve(C,b)
    from scipy.stats import chi2; so=[]
    for j in range(4):
        Xj=np.c_[B[k],Q[k][:,j]]; bj=aj(Xj,y[k],s[k])[-1]; e=np.std([aj(Xj[i],y[k][i],s[k][i])[-1] for i in rng.integers(0,n,(150,n))]); so.append(f'{list(F)[j]} {bj:+.3f}+-{e:.3f}')
    print(nome,n,'| 4 juntas p=%.3f |'%chi2.sf(ch,4),'; '.join(so),flush=True)
T=np.ones(len(d),bool); roda('all',T); roda('discovery',(d.grupo=='discovery').values); roda('confirmation',(d.grupo!='discovery').values)
r=(y-B@aj(B,y,s))/s; k=abs(r)<4; r=r[k]*s[k]; p=cross_val_predict(RF(400,min_samples_leaf=15,random_state=1,n_jobs=2),Q[k],r,cv=KFold(10,shuffle=True,random_state=2)); print('floresta: dispersao sem %.4f com %.4f mag; correlacao %.3f (acaso +-%.3f)'%(r.std(),(r-p).std(),np.corrcoef(p,r)[0,1],1/np.sqrt(len(r))))
