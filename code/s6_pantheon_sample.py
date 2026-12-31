"""Pantheon+ supernovas outside ZTF, 0.02 < z < 0.08; finds the galaxy in the 2MASS XSC. Reads no distance residual."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import requests,io,numpy as np,pandas as pd
from astropy.table import Table
s=pd.read_csv('snia_data.csv',index_col=0);p=pd.read_csv('pantheon.dat',sep=r'\s+');p=p[(p.zHD>.02)&(p.zHD<.08)&(p.HOST_LOGMASS>6)].sort_values('m_b_corr_err_DIAG').drop_duplicates('CID')
p=p[[min(np.hypot((s.ra-a)*np.cos(np.radians(b)),s.dec-b))*3600>5 for a,b in zip(p.RA,p.DEC)]].reset_index(drop=True)
t=Table(dict(k=np.arange(len(p)),ra=p.RA.to_numpy(float),dec=p.DEC.to_numpy(float))); t.write('upp.vot',format='votable',overwrite=True)
q="select t.k,g.designation,g.ra,g.dec,g.r_k20fe,g.k_m_k20fe,g.sup_phi,g.sup_ba from fp_xsc g, TAP_UPLOAD.t t where contains(point('ICRS',g.ra,g.dec),circle('ICRS',t.ra,t.dec,0.025))=1"
R=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',data=dict(QUERY=q,FORMAT='csv',UPLOAD='t,param:f'),files=dict(f=open('upp.vot','rb')),timeout=100); print(R.status_code,R.text[:200])
g=pd.read_csv(io.StringIO(R.text)); k=g.k.astype(int).values; dx=(p.RA.values[k]-g.ra)*np.cos(np.radians(g.dec))*3600; dy=(p.DEC.values[k]-g.dec)*3600; pa=np.radians(g.sup_phi.fillna(0)); a=dx*np.sin(pa)+dy*np.cos(pa); b=dx*np.cos(pa)-dy*np.sin(pa)
g['dlr']=np.hypot(a,b/g.sup_ba.fillna(1).clip(.2))/g.r_k20fe.clip(5); g=g.sort_values('dlr').drop_duplicates('k'); g=g[g.dlr<2.5]
o=p.loc[g.k.astype(int)].reset_index(drop=True)[['CID','zHEL','zHD','RA','DEC','HOST_LOGMASS','IDSURVEY']]; o['g_ra_host']=g.ra.values;o['g_dec_host']=g.dec.values;o['dlr']=g.dlr.values
o=o.rename(columns=dict(zHEL='redshift',RA='ra',DEC='dec',HOST_LOGMASS='g_mass')); o['ztfname']='PP_'+o.CID.astype(str).str.replace(r'[^A-Za-z0-9]','_',regex=True); o.sample(frac=1,random_state=1).to_csv('sample_pantheon.csv',index=False); print(len(p),len(o),o.g_mass.describe())
