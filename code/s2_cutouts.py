"""Reads only the pixels around each galaxy in the SPHEREx DR1 all-sky cube (IRSA): one request per galaxy, one connection, can be resumed.
usage: s2_cutouts.py SAMPLE.csv FOLDER MAXIMUM"""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import sys,os,re,time,requests,numpy as np,pandas as pd,astropy.units as u
from astropy_healpix import HEALPix
from astropy.coordinates import SkyCoord
from astropy.io import fits
B='https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/hips5_cube/hips_20261026/Norder5/Dir%d/Npix%d_cube.fits'
CH=[i for i in range(68) if i not in(50,51)]; LAM=pd.read_csv('channels.csv').WAVELENGTH.values; USA=[m for m,c in enumerate(CH) if any(a<LAM[c]<b for a,b in((.81,1.06),(1.52,1.86),(2.08,2.42),(2.48,3.8)))]; H=9; hp=HEALPix(32,order='nested',frame='icrs')
def pix(h,ra,dec):
    from astropy.wcs import WCS
    w=WCS(naxis=2); 
    for k in('CRPIX1','CRPIX2','CRVAL1','CRVAL2','CDELT1','CDELT2'): pass
    w.wcs.crpix=[h['CRPIX1'],h['CRPIX2']]; w.wcs.pc=[[h['PC1_1'],h['PC1_2']],[h['PC2_1'],h['PC2_2']]]; w.wcs.cdelt=[1,1]; w.wcs.ctype=['RA---HPX','DEC--HPX']; w.wcs.crval=[0,0]; w.wcs.set_pv([(2,1,4.),(2,2,3.)])
    for r in(ra,ra-360,ra+360):
        x,y=w.wcs_world2pix(r,dec,0)
        if -1<x<512 and -1<y<512: return float(x),float(y)
    return None
def partes(r):
    if r.status_code!=206: raise IOError(r.status_code)
    b=r.content; bd=b'--'+re.search('boundary=(.*)',r.headers['Content-Type'])[1].strip('"').encode(); out={}
    p=0
    while True:
        i=b.find(bd,p); j=b.find(b'\r\n\r\n',i)
        if i<0 or j<0: return out
        a,z=map(int,re.search(rb'bytes (\d+)-(\d+)/',b[i:j]).groups()); out[a]=b[j+4:j+4+z-a+1]; p=j+4+z-a+1
if __name__=='__main__':
    L=pd.read_csv(sys.argv[1]); P=sys.argv[2]; s=requests.Session(); tot=0; feitos=0; os.makedirs(P,exist_ok=True)
    for q in L.itertuples():
        if feitos>=int(sys.argv[3]): break
        f=f'{P}/{q.ztfname}.npz'
        if os.path.exists(f): continue
        t=time.time(); n=int(hp.skycoord_to_healpix(SkyCoord(q.g_ra_host*u.deg,q.g_dec_host*u.deg))); U=B%(n//10000*10000,n)
        for k in range(4):
            try:
                hd=s.get(U,headers={'Range':'bytes=2880-8639'},timeout=60); h=fits.Header.fromstring(hd.content.decode('ascii')); xy=pix(h,q.g_ra_host,q.g_dec_host)
                if xy is None: raise ValueError('fora do ladrilho')
                xi,yi=int(round(xy[0])),int(round(xy[1])); y0,y1=max(0,yi-H),min(511,yi+H); x0,x1=max(0,xi-H),min(511,xi+H)
                ini=[8640+4*(512*(512*c+y0)+x0) for c in [CH[m] for m in USA]]; N=4*(512*(y1-y0)+x1-x0+1)
                D=partes(s.get(U,headers={'Range':'bytes='+','.join(f'{a}-{a+N-1}' for a in ini)},timeout=120)); A=np.full((len(CH),2*H+1,2*H+1),np.nan,'f4')
                for m,a in zip(USA,ini):
                    v=np.frombuffer(D[a],'>f4'); v=np.r_[v,np.zeros(512-(x1-x0+1),'f4')].reshape(y1-y0+1,512)[:,:x1-x0+1]
                    A[m,y0-yi+H:y1-yi+H+1,x0-xi+H:x1-xi+H+1]=v
                sn=pix(h,q.ra,q.dec) or (np.nan,np.nan); np.savez_compressed(f,A=A,xy=[xy[0]-xi+H,xy[1]-yi+H],sn=[sn[0]-xi+H,sn[1]-yi+H],tile=n); tot+=N*len(USA); feitos+=1; print(q.ztfname,n,round(time.time()-t,1),'s',round(tot/1e6,1),'MB',flush=True); break
            except Exception as e: print(q.ztfname,'erro',repr(e)[:120],flush=True); time.sleep(5*(k+1)); s=requests.Session()
