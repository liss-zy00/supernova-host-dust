"""Checks the analysis program with invented distances."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import importlib.util as I,numpy as np,pandas as pd
from base import *
s=I.spec_from_file_location('an',os.path.join('..','code','s7_tests.py'));import sys;sys.argv=['x','discovery'];an=I.module_from_spec(s);s.loader.exec_module(an)
rg=np.random.default_rng(3); d=prepara(pd.read_csv('sample.csv')); d=d[d.grupo=='discovery'].reset_index(drop=True); X=Xbase(d); an.NP=200
b=np.array([-19.2,-.24,-.1,3.05,-.01,-.08,-.1,.06]); Q=rg.normal(size=(len(d),4)); Q[:,0]=.6*Q[:,0]-.8*(d.l_restframe_gz-1)/.4
for i,p in enumerate(an.PN): d[p]=Q[:,i]
for g in(0,0,0,.03,.06):
    d['y']=X@b+g*(d.P1-d.P1.mean())/d.P1.std()+rg.normal(size=len(d))*np.sqrt(d.V+.155**2); r=an.testa(d,an.PN); print(g,{k:r[k] for k in('n','dchi2','coef','err','cv_dlnL','cv_drms','p_perm')})
