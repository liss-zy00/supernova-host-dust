"""Gaia stars within 1 arcmin of each galaxy (IRSA TAP; only positions are sent).
usage: s3_stars.py SAMPLE.csv OUTPUT.csv"""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import sys,requests,pandas as pd,io
from astropy.table import Table
a=pd.read_csv(sys.argv[1]); fs=[]
for k in range(0,len(a),300):
    t=a.iloc[k:k+300][['g_ra_host','g_dec_host']].rename(columns={'g_ra_host':'ra','g_dec_host':'dec'}); t.insert(0,'k',range(k,k+len(t))); Table({c:t[c].to_numpy() for c in t}).write('up.vot',format='votable',overwrite=True)
    q="select t.k,g.ra,g.dec,g.phot_g_mean_mag,g.phot_rp_mean_mag,g.pm,g.pmra_error,g.parallax,g.parallax_error from gaia_dr3_source g, TAP_UPLOAD.t t where contains(point('ICRS',g.ra,g.dec),circle('ICRS',t.ra,t.dec,0.0167))=1 and g.phot_g_mean_mag<19"
    R=requests.post('https://irsa.ipac.caltech.edu/TAP/sync',data=dict(QUERY=q,FORMAT='csv',UPLOAD='t,param:f'),files=dict(f=open('up.vot','rb')),timeout=100); print(R.status_code,R.text[:200])
    fs.append(pd.read_csv(io.StringIO(R.text)))
d=pd.concat(fs); d.insert(0,'ztfname',a.ztfname.values[d.k.astype(int)]); d.to_csv(sys.argv[2],index=False); print(len(d),d.ztfname.nunique())
