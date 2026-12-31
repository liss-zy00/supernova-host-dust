"""SPHEREx spectrum of each galaxy (whole, and at the position of the supernova). Reads no supernova brightness.
Gaia stars more than 1.5 pixels from the centre are replaced by the pixel mirrored through the galaxy.
usage: s4_spectra.py FOLDER SAMPLE.csv OUTPUT_PREFIX STARS.csv"""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import sys,glob,os,numpy as np,pandas as pd
from astropy.cosmology import FlatLambdaCDM
from scipy.ndimage import map_coordinates
cos=FlatLambdaCDM(70,.3); c=pd.read_csv('channels.csv'); CH=[i for i in range(68) if i not in(50,51)]; lam=c.WAVELENGTH.values[CH]; bw=c.BANDWIDTH.values[CH]
PX=12.88; SR=(PX/206265)**2*1e9; yy,xx=np.mgrid[:19,:19]
a=pd.read_csv(sys.argv[2]).set_index('ztfname')
from astropy.wcs import WCS
W=WCS(naxis=2); W.wcs.crpix=[0,0]; W.wcs.pc=[[-.00274658203125,-.00274658203125],[.00274658203125,-.00274658203125]]; W.wcs.cdelt=[1,1]; W.wcs.ctype=['RA---HPX','DEC--HPX']; W.wcs.crval=[0,0]; W.wcs.set_pv([(2,1,4.),(2,2,3.)])
g=pd.read_csv(sys.argv[4]); g=g[(g.pm/g.pmra_error>5)|(g.parallax/g.parallax_error>5)]; g['H']=2.4e6*10**(-.4*g.phot_rp_mean_mag); GG=dict(list(g.groupby('ztfname')))
S,E,LS,LE,M=[],[],[],[],[]
for n in a.index:
    f=f'{sys.argv[1]}/{n}.npz'
    if not os.path.exists(f): continue
    try: z=np.load(f); A=z['A'].astype(float); x,y=z['xy']; sx,sy=z['sn']
    except Exception: continue
    q=a.loc[n]; kpc=1/cos.arcsec_per_kpc_proper(q.redshift).value; r=max(1.9,15/kpc/PX); d=np.hypot(xx-x,yy-y)
    m=np.zeros((19,19),bool); perto=0.; lst=[]
    for t in (GG[n].itertuples() if n in GG else []):
        p1=W.wcs_world2pix([[t.ra,t.dec],[q.g_ra_host,q.g_dec_host]],0); dx,dy=p1[0]-p1[1]; ds=np.hypot(dx,dy)
        if ds>30: continue
        if ds>1.5: mk=np.hypot(xx-x-dx,yy-y-dy)<1.3; m|=mk; lst.append((mk,t.H))
        elif ds<=1.5: perto+=t.H
    if m.any():
        iy,ix=np.where(m); ey,ex=np.round(2*y-iy).astype(int),np.round(2*x-ix).astype(int); v=(ey>=0)&(ey<19)&(ex>=0)&(ex<19); iy,ix,ey,ex=iy[v],ix[v],ey[v],ex[v]; v=~m[ey,ex]; A0=A.copy(); A[:,iy[v],ix[v]]=np.minimum(A0[:,ey[v],ex[v]],A0[:,iy[v],ix[v]]); m[iy[v],ix[v]]=False
    for mk,hh in lst:
        if (mk&m&(d<r+.5)).any(): perto+=hh   # estrela que nao deu para espelhar conta como contaminacao
    w=np.clip(r+.5-d,0,1); bg=(d>max(5,r+2))&(d<9.5); B=np.nanmedian(A[:,bg],1); s=1.4826*np.nanmedian(np.abs(A[:,bg]-B[:,None]),1)
    ruim=(np.isnan(A)&(w>0)).any((1,2)); F=np.nansum((A-B[:,None,None])*w,(1,2))*SR; e=s*np.sqrt((w**2).sum()*(1+w.sum()/bg.sum()))*SR
    F[ruim]=np.nan; S.append(F); E.append(e)
    l=np.array([map_coordinates(np.nan_to_num(i-b),[[sy],[sx]],order=1,cval=np.nan)[0] for i,b in zip(A,B)])*SR; LS.append(l); LE.append(s*SR)
    M.append(dict(ztfname=n,r_px=r,kpc_px=kpc*PX,sn_px=np.hypot(sx-x,sy-y),borda=int((np.isnan(A[60])&(w>0)).sum()),nbg=int((bg&np.isfinite(A[60])).sum()),estrela=perto,sobra=float(m[d<r+.5].mean())))
np.savez(sys.argv[3]+'.npz',F=S,E=E,L=LS,LE=LE,lam=lam,bw=bw); pd.DataFrame(M).to_csv(sys.argv[3]+'.csv',index=False); print(len(M))
