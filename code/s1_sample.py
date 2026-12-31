"""ZTF DR2 sample. No distance is computed here. Random order, stratified by mass and redshift; 60 % discovery, 40 % confirmation."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import pandas as pd,numpy as np
s=pd.read_csv('snia_data.csv',index_col=0).set_index('ztfname');g=pd.read_csv('globalhost_data.csv',index_col=0).add_prefix('g_');l=pd.read_csv('localhost_data.csv',index_col=0).add_prefix('l_')
d=s.join(g).join(l); n0=len(d)
d=d[(d.lccoverage_flag==1)&(d.fitquality_flag==1)&d.redshift.between(.02,.06)&(d.sn_type!='snia-pec')&d.c.between(-.2,.8)&(d.x1.abs()<4)]
d=d[~d.sub_type.isin(['91bg','91bg/86G','03fg','02es','iax','00cx','18byg','csm'])]; n1=len(d)
d=d[(d.g_mass>6)&d.g_ra_host.notna()&d.l_restframe_gz.notna()&d.g_restframe_gz.notna()]
r=np.random.default_rng(20261231); d['u']=r.random(len(d))
d['estrato']=pd.qcut(d.g_mass,4,labels=False)*3+pd.qcut(d.redshift,3,labels=False)
d['pos']=d.groupby('estrato').u.rank()/d.groupby('estrato').u.transform('size'); d['grupo']=np.where(d.groupby('estrato').u.rank()%5<3,'discovery','confirmation')
d=d.sort_values('pos'); d.to_csv('sample.csv'); print(n0,n1,len(d),d.grupo.value_counts().to_dict(),d.source.value_counts().to_dict(),d.g_mass.quantile([.05,.5,.95]).tolist())
