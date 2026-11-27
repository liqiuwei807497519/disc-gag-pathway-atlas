"""Check the four new analysis layers from delivered data; optional raw-engine refits."""
from pathlib import Path
import argparse,sys,subprocess
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm
from path_coloc import lab,posterior
from pathway_inputs import SRC,ROOT
def checks():
    s=pd.read_csv(SRC/'SMR HEIDI full family.tsv',sep='\t');ss=s.dropna(subset='p_SMR');np.testing.assert_allclose(ss.b_SMR,ss.b_GWAS/ss.b_eQTL,rtol=.002,atol=3e-5)
    z=pd.read_csv(SRC/'Regional focal variants.tsv.gz',sep='\t');q=pd.read_csv(SRC/'Colocalization full family.tsv',sep='\t').set_index(['gene','tissue'])
    for key,w in z.groupby(['gene','tissue']):
        row=q.loc[key]
        if pd.isna(row.H4):continue
        a=lab(w.beta,w.se,.2);b=lab(w.qb,w.qs,.15)
        for pp,col in [(1e-6,'H4_sceptical'),(1e-5,'H4'),(5e-5,'H4_higher')]:np.testing.assert_allclose(posterior(a,b,pp)[-1],row[col],atol=3e-5)
    u=pd.read_csv(SRC/'Donor state comparisons.tsv',sep='\t');c=pd.read_csv(SRC/'Cell state tests.tsv',sep='\t')
    d=u.groupby(['cohort','signature','state']).contrast.mean();k=c[c.contrast.notna()].set_index(['cohort','signature','state']);np.testing.assert_allclose(k.contrast,d.reindex(k.index),atol=3e-6)
    for nm,valid in [('FinnGen phenome all','test_eligible'),('UK Biobank phenome','eligible')]:
        d=pd.read_csv(SRC/(nm+'.tsv.gz'),sep='\t');ok=d[valid]
        np.testing.assert_allclose(np.minimum(1,d.loc[ok,'pval']*d.loc[ok,'family_slots']),d.loc[ok,'bonferroni'],atol=3e-9)
    print('Native effect ratios, regional posterior sensitivities, donor-balanced group contrasts and both complete phenome families verified.')
def native(work,exe):
    available=[(work,work/'ld',work/'IDD.ma',x)for x in ['eQTLGen','Muscle_Skeletal','Nerve_Tibial','Cells_Cultured_fibroblasts','Whole_Blood']]
    j=work/'joint_SMR';available.extend((j,j,j/'disease.ma',x)for x in ['QTD000519','QTD000524','QTD000529'])
    for base,ld,gwas,tissue in available:
        for pop in ['FIN','EUR']:
            prefix=base/tissue/'qtl';out=base/tissue/('replay_'+pop)
            cmd=[exe,'--bfile',str(ld/pop),'--gwas-summary',str(gwas),'--beqtl-summary',str(prefix),'--peqtl-smr','5e-8','--thread-num','2','--out',str(out)]
            with out.with_suffix('.log').open('w')as f:subprocess.run(cmd,check=True,stdout=f,stderr=subprocess.STDOUT)
            orig=pd.read_csv(base/tissue/('result_'+pop+'.smr'),sep='\t').sort_values('probeID').reset_index(drop=True)
            new=pd.read_csv(out.with_suffix('.smr'),sep='\t').sort_values('probeID').reset_index(drop=True);pd.testing.assert_frame_equal(orig,new,check_exact=False,rtol=1e-5,atol=1e-10)
    print('16 native runs checked.')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--native-work',type=Path);p.add_argument('--smr');args=p.parse_args();checks()
    if args.native_work and args.smr:native(args.native_work.resolve(),args.smr)

