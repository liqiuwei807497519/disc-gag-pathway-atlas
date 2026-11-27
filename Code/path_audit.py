"""Independently cross-check the released summaries and prepare traceable regional plot data."""
from pathlib import Path
import json,hashlib,sys
import numpy as np,pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm
from pathway_inputs import W,SRC,ROOT,put
from path_harmonize import TISSUES,EC
from path_joint_regions import CODES
from path_coloc import iterbesd,lab,posterior
def validate():
    checked=[];name=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t').set_index('ensembl').gene.to_dict()
    focus=[]
    for t in [*TISSUES,*CODES]:
        joint=t in CODES;path=W/'joint_SMR'/t if joint else W/t;fn=path/'qtl';esi=pd.read_csv(str(fn)+'.esi',sep=r'\s+',names=EC)
        out=pd.read_csv(path/'result_FIN.smr',sep='\t').set_index('probeID')
        if not joint:h=pd.read_csv(path/'harmonized.tsv.gz',sep='\t').set_index('row')
        else:
            j=pd.read_csv(W/(t+' joint aligned.tsv.gz'),sep='\t')
            j['coord_key']=j.chr.astype(str)+':'+j.bp38.astype(str)+':'+j.ref+':'+j.alt
        for probe,q in iterbesd(fn):
            gene=name.get(probe,probe);z=q.merge(esi.reset_index(names='row')[['row','rs','a1','a2']],on='row',validate='one_to_one')
            if probe in out.index:
                n=out.loc[probe];a=z[z.rs==n.topSNP].iloc[0];sgn=1 if n.A1==a.a1 else -1;assert {n.A1,n.A2}=={a.a1,a.a2}
                assert np.isclose(n.b_eQTL,sgn*a.qb,rtol=2e-4,atol=2e-6) and np.isclose(n.se_eQTL,a.qs,rtol=2e-4,atol=2e-6),(t,probe)
                checked.append([t,gene,n.topSNP,n.b_eQTL,sgn*a.qb,n.b_SMR,n.b_GWAS/n.b_eQTL])
            if gene not in ['FUT8','CHST3','SPOCK2','ST3GAL6'] or (not joint and t!='eQTLGen'):continue
            if not joint:
                y=h.join(q.set_index('row')[['qb','qs']],how='inner').copy();y['qb']*=y.orientation
            else:y=j[j.gene==gene].copy()
            epi=pd.read_csv(W/'probes.tsv',sep='\t')if not joint else None
            if not joint:
                center=epi[(epi.tissue=='eQTLGen')&(epi.probe==probe)].iloc[0];y=y[(abs(y.bp38-center.bp38)<=1000000)&(abs(y.bp37-center.bp37)<=1000000)&y.eqtl_af.between(.01,.99)]
            if not len(y):continue
            y['gene']=gene;y['tissue']=CODES[t]if joint else t;y['qtl_p']=2*norm.sf(np.abs(y.qb/y.qs));focus.append(y[['gene','tissue','chr','bp38','ref','alt','rs','beta','se','p','qb','qs','qtl_p']])
    check=pd.DataFrame(checked,columns=['dataset','gene','index','native_exposure_beta','file_exposure_beta','native_ratio','reconstructed_ratio']);put('Instrument crosscheck',check)
    paired=pd.concat(focus,ignore_index=True);paired.to_csv(SRC/'Regional focal variants.tsv.gz',sep='\t',index=False)
    allc=pd.read_csv(SRC/'Colocalization full family.tsv',sep='\t');rc=[]
    for (gene,t),v in paired.groupby(['gene','tissue']):
        rec=allc[(allc.gene==gene)&(allc.tissue==t)]
        if not len(rec) or pd.isna(rec.iloc[0].H4):continue
        a,b=lab(v.beta,v.se,.2),lab(v.qb,v.qs,.15);h=posterior(a,b,1e-5)
        np.testing.assert_allclose(h,rec.iloc[0][['H0','H1','H2','H3','H4']].to_numpy(float),atol=3e-5);rc.append([gene,t,len(v),v.p.min(),v.qtl_p.min(),h[4]])
    put('Regional reconstruction',pd.DataFrame(rc,columns=['gene','tissue','SNPs','min_gwas_p','min_qtl_p','H4']))
    print(len(check),'SMR effect and ratio checks;',len(rc),'regional reconstructions')
if __name__=='__main__':validate()

