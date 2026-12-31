"""External test: Pantheon+ supernovas outside ZTF, with the magnitude already standardised by that release (m_b_corr). Base model: mass only."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import json,numpy as np,pandas as pd
from scipy.stats import chi2
from base import fit,sint,cos
p=pd.read_csv('pantheon.dat',sep=r'\s+'); p['CID']=p.CID.astype(str); a=pd.read_csv('sample_pantheon.csv',dtype={'CID':str}); m=pd.read_csv('measures_pantheon.csv').drop(columns=['r_px']).merge(a[['ztfname','CID','g_mass']],on='ztfname')
p['w']=1/p.m_b_corr_err_DIAG**2; q=p.groupby('CID').apply(lambda t:pd.Series(dict(mb=np.average(t.m_b_corr,weights=t.w),e=t.m_b_corr_err_DIAG.min(),zHD=t.zHD.iloc[0],zHEL=t.zHEL.iloc[0]))).reset_index()
d=m.merge(q,on='CID'); d['y']=d.mb-cos.distmod(d.zHD.values).value-5*np.log10((1+d.zHEL)/(1+d.zHD)); d['V']=d.e**2
ok=(d.snH>5)&(d.borda==0)&(d.nbg>60)&(d.estrela<.15)&(d.eEW<.03)&d.P3.notna()&(d.eP4<.3); d['P1']=d.EW.clip(-.03,.09); d['P2']=np.arcsinh(d.P2lin/3e-5).clip(-3,4)
for c in('P3','P4'): d[c]=d[c].clip(*d[c][ok].quantile([.01,.99]))
n0=len(d); d=d[ok]; X=np.c_[np.ones(len(d)),(d.g_mass>10)*1.,d.g_mass-10]; k=np.ones(len(d),bool)
for _ in range(5): s2=sint(X[k],d.y.values[k],d.V.values[k]); b=fit(X[k],d.y.values[k],d.V.values[k],s2)[0]; k=np.abs(d.y.values-X@b)<4*np.sqrt(d.V.values+s2)
d=d[k];X=X[k];y=d.y.values;V=d.V.values; Q=d[['P1','P2','P3','P4']].values; Q=(Q-Q.mean(0))/Q.std(0); c0=fit(X,y,V,s2)[2]; print('medidas',n0,'usadas',len(d),'sint',s2**.5,'rms',np.std(y-X@b)); R=dict(n=len(d))
for nome,i in(('4',[0,1,2,3]),('P1',[0]),('P2',[1]),('P3',[2]),('P4',[3])):
    b,C,ch=fit(np.c_[X,Q[:,i]],y,V,s2); R[nome]=dict(coef=b[3:].tolist(),erro=np.sqrt(np.diag(C))[3:].tolist(),dchi2=c0-ch,p=chi2.sf(c0-ch,len(i))); print(nome,{a:np.round(v,4).tolist() for a,v in R[nome].items()})
json.dump(R,open('pantheon.json','w'),default=float,indent=1)
