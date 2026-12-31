"""Joins the SPHEREx measures and the distances. usage: s7_tests.py discovery|confirmation|all"""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import sys,json,numpy as np,pandas as pd
from base import *
G=sys.argv[1]; rg=np.random.default_rng(7); NP=2000
PN=['P1','P2','P3','P4']
def carrega():
    d=pd.read_csv('sample.csv').merge(pd.read_csv('measures.csv'),on='ztfname'); d=prepara(d)
    ok=(d.snH>5)&(d.borda==0)&(d.nbg>60)&(d.estrela<.15)&d.EW.notna()&(d.eEW<.03)&d.P3.notna()&d.P4.notna()&(d.eP4<.3); d['ok']=ok
    d['P1']=d.EW.clip(-.03,.09); d['P2']=np.arcsinh(d.P2lin/3e-5).clip(-3,4)
    lo,hi=d.P3[ok].quantile([.01,.99]); d['P3']=d.P3.clip(lo,hi); lo,hi=d.P4[ok].quantile([.01,.99]); d['P4']=d.P4.clip(lo,hi); d['LM']=d.LH-d.g_mass
    return d
def z(v,ref): return (v-ref.mean(0))/ref.std(0)
def cv(X0,X1,y,V,s2,rep=20,K=10):
    n=len(y); a=[];b=[]
    for _ in range(rep):
        f=rg.permutation(n)%K; p0=np.zeros(n);p1=np.zeros(n)
        for k in range(K):
            t=f!=k; p0[~t]=X0[~t]@fit(X0[t],y[t],V[t],s2)[0]; p1[~t]=X1[~t]@fit(X1[t],y[t],V[t],s2)[0]
        w=1/(V+s2); a.append(.5*((y-p0)**2*w-(y-p1)**2*w).sum()); b.append(np.sqrt(((y-p1)**2*w).sum()/w.sum())-np.sqrt(((y-p0)**2*w).sum()/w.sum()))
    return np.mean(a),np.mean(b)
def testa(d,cols,massa=True,local=True,perm=True,extra=None):
    X0=Xbase(d,massa,local); 
    if extra is not None: X0=np.c_[X0,z(d[extra].values,d[extra].values)]
    k,s2=limpa(d,X0); d=d[k]; X0=X0[k]; y=d.y.values;V=d.V.values; Q=z(d[cols].values,d[cols].values); X1=np.c_[X0,Q]
    b0,_,c0=fit(X0,y,V,s2); b1,C,c1=fit(X1,y,V,s2); r=dict(n=len(d),sint0=s2**.5,sint1=sint(X1,y,V)**.5,dchi2=c0-c1,coef=dict(zip(cols,b1[-len(cols):].round(4))),err=dict(zip(cols,np.sqrt(np.diag(C))[-len(cols):].round(4))))
    r['cv_dlnL'],r['cv_drms']=cv(X0,X1,y,V,s2)
    if perm:
        o=np.lexsort((d.l_restframe_gz.values,pd.qcut(d.g_mass,8,labels=False).values)); bl=np.arange(len(o))//8; q=[]
        for _ in range(NP):
            j=o[np.lexsort((rg.random(len(o)),bl))]; Qp=np.empty_like(Q); Qp[o]=Q[j]; q.append(c0-fit(np.c_[X0,Qp],y,V,s2)[2])
        r['p_perm']=(1+np.sum(np.array(q)>=r['dchi2']))/(NP+1)
    return r
if __name__=='__main__':
    d=carrega(); d=d if G=='all' else d[d.grupo==G]; print(G,'measured',len(d),'used',d.ok.sum()); print({c:int((~v).sum()) for c,v in dict(sn=d.snH>5,borda=d.borda==0,estrela=d.estrela<.15,eEW=d.eEW<.03).items()}); d=d[d.ok]
    R={}
    def m(nome,*a,**k): R[nome]=testa(*a,**k); print(nome,{q:(round(float(v),4) if not isinstance(v,dict) else {i:float(j) for i,j in v.items()}) for q,v in R[nome].items()},flush=True)
    m('all four',d,PN)
    for c in PN: m(c,d,[c])
    m('all four, base model without mass and colour',d,PN,massa=False,local=False)
    m('control: 1.6 um luminosity',d,['LH']); m('all four, with 1.6 um luminosity in base',d,PN,extra=['LH'])
    m('PAH (P1, P2)',d,['P1','P2']); m('colours (P3, P4)',d,['P3','P4'])
    m('redshift of the galaxy only',d[d.source=='z_gal'],PN); m('z > 0.03',d[d.redshift>.03],PN); m('c < 0.3',d[d.c<.3],PN); m('without 91T-like',d[d.sub_type!='91t'],PN); m('log mass > 9.5',d[d.g_mass>9.5],PN)
    L=d[(d.redshift<.035)&(d.l_eEW<.03)&d.l_P3.notna()].copy(); L['l_EW']=L.l_EW.clip(-.05,.12); m('at the supernova position, z < 0.035',L,['l_EW','l_P3'],perm=len(L)>60)
    json.dump(R,open(f'tests_{G}.json','w'),default=float,indent=1)
