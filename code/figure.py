"""The figure of the README. Runs after s10_summary.py."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import numpy as np,pandas as pd,matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
BL,OR,GN,TX,MU='#2a78d6','#eb6834','#1baf7a','#0b0b0b','#52514e'
plt.rcParams.update({'font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#c3c2b7','text.color':TX,'axes.labelcolor':MU,'xtick.color':MU,'ytick.color':MU,'figure.facecolor':'#fcfcfb','axes.facecolor':'#fcfcfb'})
f,ax=plt.subplots(1,3,figsize=(16,5.3),layout='constrained',gridspec_kw=dict(width_ratios=[1,1.25,1])); f.get_layout_engine().set(wspace=.05)
Z=np.load('spectra.npz'); m=pd.read_csv('measures.csv').merge(pd.read_csv('sample.csv')[['ztfname','g_restframe_gz','redshift','g_mass']],on='ztfname'); lam=Z['lam'][50:66]; F=Z['F'][:,50:66]; ok=(m.eEW<.03)&(m.estrela<.15)&(m.g_mass>9.5)&(m.snH>5); bins=np.arange(2.5,3.64,.06)
A=ax[0]
for q,c,n in((m.g_restframe_gz<1.0,BL,'blue galaxies, forming stars'),(m.g_restframe_gz>1.3,OR,'red galaxies, almost no new stars')):
    k=np.where(ok&q)[0]; L=lam/(1+m.redshift.values[k])[:,None]; G=F[k]; N=np.array([np.nanmedian(g[(l>2.7)&(l<3.1)]) for g,l in zip(G,L)]); Y=(G/N[:,None]).ravel(); l=L.ravel(); A.plot(bins+.03,[np.nanmedian(Y[(l>=b)&(l<b+.06)]) for b in bins],color=c,lw=2,marker='o',ms=5,label=f'{n} ({len(k)})')
A.set(ylim=(.75,1.4),xlabel='wavelength in the galaxy (µm)',ylabel='relative brightness'); A.text(3.33,1.215,'PAH dust, 3.3 µm',color=MU); A.legend(frameon=False,loc='upper left',fontsize=10); A.set_title('SPHEREx sees the dust band',loc='left',fontsize=12)
E=pd.read_csv('../results/effects_mag_per_sd.csv'); T=pd.read_csv('../results/tests.csv'); nn=lambda s:int(T[T['sample']==s].n.iloc[0]); A=ax[1]
for s,(k,n,c) in enumerate((('discovery',f"ZTF, discovery ({nn('discovery')})",BL),('confirmation',f"ZTF, confirmation ({nn('confirmation')})",OR),('pantheon',f"Pantheon+ ({nn('Pantheon+ outside ZTF')})",GN))): A.errorbar(np.arange(4)+(s-1)*.2,E[k],1.96*E[k+'_err'],fmt='o',color=c,ms=8,lw=2,label=n)
A.axhline(0,color='#8a8983',lw=1); A.set_xticks(range(4),['PAH\nstrength','PAH per\nstellar mass','colour\n1.6 / 0.9 µm','colour\n3.3 / 2.2 µm']); A.set(ylim=(-.055,.105),ylabel='effect on brightness (mag per standard deviation)'); A.legend(frameon=False,loc='upper right',fontsize=10); A.set_title('Nothing shows up in all three samples (bars: 95 %)',loc='left',fontsize=12)
S=pd.read_csv('../results/fake_signals.csv'); A=ax[2]; g=S.groupby('fake_effect_mag_per_sd').found; x=g.mean().index
A.fill_between(x,100*g.min(),100*g.max(),color=BL,alpha=.22,lw=0); A.plot(x,100*g.mean(),color=BL,lw=2,marker='o',ms=7); A.set(xlabel='fake effect added (mag per standard deviation)',ylabel='how often the test finds it (%)',ylim=(-3,104)); A.text(.056,52,'mean and range\nof the four measures',color=MU); A.set_title('An effect of 0.07 mag would be seen',loc='left',fontsize=12)
for a in ax: a.grid(axis='y',color='#e6e5df',lw=.8); a.set_axisbelow(True)
f.savefig('../figures/supernovas.png',dpi=110); print(g.min(),g.max())
