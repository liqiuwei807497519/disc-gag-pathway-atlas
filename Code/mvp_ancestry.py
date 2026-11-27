"""Reorient each source effect before inverse-variance synthesis of MVP Phecode 722."""
from age_bridge import OUT,source,write
import numpy as np,pandas as pd
from scipy.stats import norm,chi2,t
def synth(d):
    b=d['beta'].to_numpy();s=d['se'].to_numpy();k=len(b);w=1/s**2
    mu=np.average(b,weights=w);se=np.sqrt(1/sum(w));Q=np.sum(w*(b-mu)**2);C=sum(w)-sum(w*w)/sum(w)
    tau=max(0,(Q-k+1)/C) if k>1 else np.nan
    rw=1/(s*s+tau);rm=np.average(b,weights=rw);rse=np.sqrt(max(1,np.sum(rw*(b-rm)**2)/(k-1))/sum(rw)) if k>1 else np.nan
    crit=t.ppf(.975,k-1) if k>1 else np.nan
    return {'k':k,'OR':np.exp(mu),'CI_lo':np.exp(mu-1.96*se),'CI_hi':np.exp(mu+1.96*se),'p':2*norm.sf(abs(mu/se)),'Q':Q,'p_heterogeneity':chi2.sf(Q,k-1)if k>1 else np.nan,'I2':max(0,(Q-k+1)/Q)*100 if k>1 and Q>0 else np.nan,'tau2_DL':tau,'RE_OR':np.exp(rm),'RE_low_mKH':np.exp(rm-crit*rse),'RE_high_mKH':np.exp(rm+crit*rse)}
def run():
    records=[]
    for group in ['EUR','AFR','AMR']:
        d=pd.read_csv(OUT/f'MVP39_Phe_722_{group}.tsv',sep='\t')
        for _,r in d.iterrows():
            var=r.FinnGen_representative;chrom,pos,ref,alt=var.split(':')
            if r.QC_status!='PASS':continue
            assert r.MVP_match_count==1 and {ref,alt}=={r.MVP_REF,r.MVP_ALT}
            sign=1 if r.MVP_effect_allele==alt else -1;assert r.MVP_effect_allele in (ref,alt)
            lo,hi=map(float,r.MVP_CI_effect_allele.split(','));beta=sign*np.log(r.MVP_OR_effect_allele);se=(np.log(hi)-np.log(lo))/(2*norm.ppf(.975))
            assert se>0 and np.isclose(np.exp(beta),r.MVP_OR_FinnGen_ALT)
            records.append([var,r.MVP_SNP_ID,ref,alt,group,beta,se,np.exp(beta),*sorted((lo**sign,hi**sign)),r.MVP_imputation_r2])
    a=pd.DataFrame(records,columns=['variant','rsid','ref','effect_allele','ancestry','beta','se','OR','CI_lo','CI_hi','imputation_r2'])
    assert not a.duplicated(['variant','ancestry']).any();write('MVP aligned stratum effects',a)
    m=[]
    for v,w in a.groupby('variant'):
        if len(w)<2:continue
        for subset,sub in [('all available',w),('AFR and AMR only',w[w.ancestry!='EUR'])]:
            if len(sub)<2:continue
            m.append(dict(variant=v,rsid=w.rsid.iloc[0],subset=subset,strata=','.join(sub.ancestry),**synth(sub)))
    d=pd.DataFrame(m);d['Bonferroni39']=np.minimum(d.p*39,1);write('MVP transancestry meta',d)
    dosage=pd.read_csv(OUT/'Reference genotype dosages.tsv',sep='\t').query("rsid=='rs4148932' and counted_allele=='C'")
    focal=a.query("rsid=='rs4148932'").set_index('ancestry');index=[]
    for group,freq in dosage.groupby('reference_panel'):
        weights=freq.individuals/freq.individuals.sum();G=freq.dosage.to_numpy();n=int(freq.individuals.sum())
        if group not in focal.index:
            index.append([group,n,np.nan,np.nan,np.nan,np.nan,'MVP stratum unavailable']);continue
        row=focal.loc[group]
        values=[np.average(x**G,weights=weights)for x in [row.OR,row.CI_lo,row.CI_hi]]
        index.append([group,n,row.OR,*values,'Reference composition held fixed; clinical effect transferred as a scenario'])
    write('Genotype odds scenarios',pd.DataFrame(index,columns=['reference_panel','sample_n','per_C_clinical_OR','mean_genotype_odds_multiplier','effect_limit_low','effect_limit_high','interpretation']))
if __name__=='__main__':run()

