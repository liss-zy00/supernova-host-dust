"""Confirmation half (opened once, coefficients frozen from the discovery half), pooled sample, limits and fake signals."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import importlib.util as I,sys,json,numpy as np
from scipy.stats import chi2
sys.argv=['x','all']; s=I.spec_from_file_location('an',os.path.join('..','code','s7_tests.py')); an=I.module_from_spec(s); s.loader.exec_module(an)
from base import *
rg=np.random.default_rng(11); d=an.carrega(); d=d[d.ok]; D,C=d[d.grupo=='discovery'],d[d.grupo=='confirmation']; PN=an.PN; J={}
def prep(x):
    X=Xbase(x); k,s2=limpa(x,X); return x[k],X[k],s2
D,XD,sD=prep(D); C,XC,sC=prep(C); mu,sg=D[PN].values.mean(0),D[PN].values.std(0)
for cols in(PN,['P1'],['P2'],['P3'],['P4']):
    i=[PN.index(c) for c in cols]; QD=((D[PN].values-mu)/sg)[:,i]; QC=((C[PN].values-mu)/sg)[:,i]; bD,cD,_=fit(np.c_[XD,QD],D.y.values,D.V.values,sD); g=bD[-len(i):]
    y,V=C.y.values,C.V.values; c0=fit(XC,y,V,sC)[2]; cf=fit(XC,y-QC@g,V,sC)[2]; bl,Cl,cl=fit(np.c_[XC,QC],y,V,sC); amp=fit(np.c_[XC,QC@g],y,V,sC); 
    J['+'.join(cols)]=dict(n=len(C),frozen_gain=c0-cf,amplitude=amp[0][-1],erro_amp=amp[1][-1,-1]**.5,free=bl[-len(i):].tolist(),erro=np.sqrt(np.diag(Cl))[-len(i):].tolist(),dchi2_free=c0-cl,p_free=chi2.sf(c0-cl,len(i)))
    print('confirmation',cols,{k:np.round(v,4).tolist() for k,v in J['+'.join(cols)].items()},flush=True)
A,XA,sA=prep(d); Q=(A[PN].values-A[PN].values.mean(0))/A[PN].values.std(0); y,V=A.y.values,A.V.values; b0,_,c0=fit(XA,y,V,sA)
print('junta n',len(A),'sint base',sA**.5,'rms base',np.std(y-XA@b0))
for j,c in enumerate(PN):
    b,K,ch=fit(np.c_[XA,Q[:,j]],y,V,sA); lim=abs(b[-1])+1.96*K[-1,-1]**.5; r=Q[:,j]-XA@np.linalg.lstsq(XA,Q[:,j],rcond=None)[0]; J['pooled_'+c]=dict(b=b[-1],e=K[-1,-1]**.5,dchi2=c0-ch,p=chi2.sf(c0-ch,1),lim95=lim,frac_var95=(lim*r.std())**2/sA); print('junta',c,{k:round(float(v),4) for k,v in J['pooled_'+c].items()})
# fraction da dispersao intrinseca explicada pelas 4 (corrigida pelo acaso) + bootstrap
QR=Q-XA@np.linalg.lstsq(XA,Q,rcond=None)[0]
def frac(ii):
    b,K,_=fit(np.c_[XA[ii],Q[ii]],y[ii],V[ii],sA); g=b[-4:]; S=np.cov(QR.T); return (g@S@g-np.trace(S@K[-4:,-4:]))/sA
f0=frac(np.arange(len(A))); bs=[frac(rg.integers(0,len(A),len(A)))-np.nan_to_num(0) for _ in range(1000)]; J['fraction']=dict(valor=f0,boot95=np.percentile(bs,[2.5,95,97.5]).tolist()); print('fraction da variancia intrinseca explicada',J['fraction'])
# sinal falso: magnitudes sinteticas (modelo base + ruido) + efeito g por desvio padrao em P1 ou P2
for c in('P1','P2','P3','P4'):
    j=PN.index(c)
    for g in(0,.02,.03,.04,.05,.07,.1):
        a=[];rec=[]; gd=(A.grupo=='discovery').values
        for _ in range(300):
            yy=XA@b0+rg.normal(size=len(A))*np.sqrt(V+sA)+g*Q[:,j]; p=[]
            for m in(gd,~gd):
                b1,K,c1=fit(np.c_[XA[m],Q[m]],yy[m],V[m],sA); cb=fit(XA[m],yy[m],V[m],sA)[2]; bb,KK,c2=fit(np.c_[XA[m],Q[m,j]],yy[m],V[m],sA); p.append((chi2.sf(cb-c1,4),bb[-1],chi2.sf(cb-c2,1)))
            a.append((p[0][0]<.01,p[0][0]<.01 and p[1][2]<.05 and p[0][1]*p[1][1]>0)); rec.append(p[0][1])
        J[f'fake_{c}_{g}']=dict(desc=float(np.mean([x[0] for x in a])),criterion=float(np.mean([x[1] for x in a])),rec=float(np.mean(rec))); print('falso',c,g,J[f'fake_{c}_{g}'],flush=True)
json.dump(J,open('confirmation.json','w'),default=float,indent=1)
