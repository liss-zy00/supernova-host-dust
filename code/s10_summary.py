"""Collects the numbers of the previous steps into results/."""
import os; os.chdir(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","data"))
import json,sys,pandas as pd
R='../results/'; J=json.load(open('confirmation.json'));D=json.load(open('tests_discovery.json'));A=json.load(open('tests_all.json'));P=json.load(open('pantheon.json'))
PN={'P1':'PAH width','P2':'PAH per mass','P3':'colour 1.6/0.9 um','P4':'colour 3.3/2.2 um'}
pd.DataFrame([dict(measure=n,discovery=D[c]['coef'][c],discovery_err=D[c]['err'][c],confirmation=J[c]['free'][0],confirmation_err=J[c]['erro'][0],confirmation_p=J[c]['p_free'],ztf_all=J['pooled_'+c]['b'],ztf_all_err=J['pooled_'+c]['e'],ztf_all_p=J['pooled_'+c]['p'],ztf_all_limit95=J['pooled_'+c]['lim95'],pantheon=P[c]['coef'][0],pantheon_err=P[c]['erro'][0],pantheon_p=P[c]['p']) for c,n in PN.items()]).round(4).to_csv(R+'effects_mag_per_sd.csv',index=False)
o=[]
for s,T in(('discovery',D),('ZTF, all',A)):
    for k,v in T.items(): o.append(dict(sample=s,test=PN.get(k,k),n=v['n'],p_permutation=round(v['p_perm'],4),chi2_gain=round(v['dchi2'],2),change_in_scatter_out_of_sample_mag=round(v['cv_drms'],5)))
c=J['P1+P2+P3+P4']; o.append(dict(sample='confirmation',test='all four, coefficients frozen from discovery',n=c['n'],chi2_gain=round(c['frozen_gain'],2))); o.append(dict(sample='confirmation',test='all four, free coefficients (p from chi2)',n=c['n'],p_permutation=round(c['p_free'],4),chi2_gain=round(c['dchi2_free'],2)))
o.append(dict(sample='Pantheon+ outside ZTF',test='all four (p from chi2)',n=P['n'],p_permutation=round(P['4']['p'],4),chi2_gain=round(P['4']['dchi2'],2))); pd.DataFrame(o).to_csv(R+'tests.csv',index=False)
pd.DataFrame([dict(measure=n,fake_effect_mag_per_sd=g,found=J[f'fake_{c}_{g}']['criterion'],recovered_mean=round(J[f'fake_{c}_{g}']['rec'],4)) for c,n in PN.items() for g in(0,.02,.03,.04,.05,.07,.1)]).round(3).to_csv(R+'fake_signals.csv',index=False)
f=J['fraction']; pd.DataFrame([dict(share_of_leftover_variance=f['valor'],low_2p5=f['boot95'][0],high_95=f['boot95'][1],high_97p5=f['boot95'][2])]).round(4).to_csv(R+'share_explained.csv',index=False)
C=dict(ztfname='name',EW='pah_width_um',eEW='pah_width_err_um',LPAH='pah_luminosity_Lsun',P3='colour_1p6_0p9_mag',eP3='colour_1p6_0p9_err',P4='colour_3p3_2p2_mag',eP4='colour_3p3_2p2_err',H='flux_1p6um_mJy',snH='signal_to_noise_1p6um',estrela='star_contamination',borda='pixels_missing',l_EW='pah_width_at_sn_um',l_eEW='pah_width_at_sn_err_um')
sys.argv=['x','all']; sys.path.insert(0,'../code'); import s7_tests as t
for a,b in(('measures.csv','galaxies_ztf.csv'),('measures_pantheon.csv','galaxies_pantheon.csv')):
    d=pd.read_csv(a)[list(C)].rename(columns=C)
    if 'ztf' in b: d.insert(1,'passed_cuts',d.name.isin(set(t.carrega().query('ok').ztfname)).astype(int))
    d.round(5).to_csv(R+b,index=False); print(b,len(d),d.get('passed_cuts',pd.Series([0])).sum())
