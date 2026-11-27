"""Age-specific burden, within-grade donor comparisons and reference allele frequencies."""
from pathlib import Path
import itertools, json, math
import numpy as np
import pandas as pd
from scipy.stats import rankdata, spearmanr
ROOT=Path(__file__).resolve().parents[1];SRC=ROOT/'Source';OUT=SRC/'Age and turnover'
def source(n):return pd.read_csv(SRC/(n+'.tsv.gz'),sep='\t')
def write(n,d):d.to_csv(OUT/(n+'.tsv'),index=False,sep='\t',float_format='%.12g')
def fdr(values):
    x=np.asarray(values);res=np.full(len(x),np.nan);valid=np.flatnonzero(np.isfinite(x));order=valid[np.argsort(x[valid])]
    if len(order):res[order]=np.minimum(1,np.minimum.accumulate((x[order]*len(order)/np.arange(1,len(order)+1))[::-1])[::-1])
    return res
def statistic(x,y,grades=None):
    x=rankdata(x);y=rankdata(y)
    groups=[np.arange(len(x))] if grades is None else [np.flatnonzero(grades==g)for g in np.unique(grades)]
    for ind in groups:
        x[ind]-=x[ind].mean();y[ind]-=y[ind].mean()
    den=np.linalg.norm(x)*np.linalg.norm(y)
    return (float(x@y/den) if den>1e-12 else np.nan),x,y,groups,den
def conditional(x,y,grade,rng):
    effect,x,y,groups,den=statistic(x,y,grade)
    if not np.isfinite(effect):return effect,np.nan,0,'unidentified'
    ways=math.prod(math.factorial(len(g))for g in groups)
    if ways<=25000:
        null=np.zeros(1)
        for g in groups:
            a=np.array([x[g]@y[list(k)]for k in itertools.permutations(g)])
            null=(null[:,None]+a).ravel()
        return effect,float(np.mean(abs(null/den)>=abs(effect)-1e-12)),ways,'exact within severity'
    repetitions=19999
    v=np.zeros(repetitions)
    for g in groups:
        pi=np.argsort(rng.random((repetitions,len(g))),axis=1)
        v+=(y[g][pi]*x[g]).sum(axis=1)
    return effect,float((1+np.sum(abs(v/den)>=abs(effect)-1e-12))/(1+repetitions)),repetitions,'Monte Carlo within severity'
def donors():
    d=source('Disc matrix donor profiles');meta=source('Expanded inputs/donor metadata')
    assert not meta.duplicated(['cohort','donor']).any()
    d=d.merge(meta[['cohort','donor','severity','severity_definition']],left_on=['source','donor'],right_on=['cohort','donor'],validate='many_to_one')
    assert not d.duplicated(['source','donor','gene']).any()
    a=d[d.age.notna()&d.eligible_gene.eq(True)&d.expression.notna()&d.severity.notna()].copy()
    write('Donor age inputs',a[['source','donor','gene','age','severity','expression','units','source_tissue_scope']])
    rr=[];rng=np.random.default_rng(230819)
    for (cohort,gene),w in a.groupby(['source','gene']):
        x=w.age.to_numpy();y=w.expression.to_numpy();grade=w.severity.to_numpy();raw,_,_,_,_=statistic(x,y);partial,p,B,how=conditional(x,y,grade,rng)
        omitted=[statistic(np.delete(x,k),np.delete(y,k),np.delete(grade,k))[0]for k in range(len(w))];valid=[v for v in omitted if np.isfinite(v)]
        rr.append({'source':cohort,'gene':gene,'n':len(w),'min_age':x.min(),'max_age':x.max(),'severity_levels':w.severity.nunique(),'age_grade_rho':statistic(x,grade)[0],'crude_rho':raw,'within_grade_rho':partial,'permutation_p':p,'permutations':B,'permutation_type':how,'loo_min':min(valid,default=np.nan),'loo_max':max(valid,default=np.nan),'loo_evaluable':len(valid)})
    res=pd.DataFrame(rr);res['q_all_evaluable_pairs']=fdr(res.permutation_p);res['q_CHST3_family']=np.nan;idx=res.gene=='CHST3';res.loc[idx,'q_CHST3_family']=fdr(res.loc[idx,'permutation_p'])
    write('Cohort age associations',res)
    d=source('Human disc disaccharide composition');m=d.pivot(index=['region','age_stratum'],columns='species',values='reported_percent').reset_index()
    m['ratio']=m['Di-6S']/m['Di-4S'];lv=source('Liu MRM Table 3');rows=[]
    for reg,w in m.groupby('region'):
        q=w.set_index('age_stratum')
        for ep in ['Di-6S','Di-4S','ratio']:
            rows.append(['Martins',reg,ep,'Middle','Older',q.at['Middle',ep],q.at['Older',ep],q.at['Older',ep]/q.at['Middle',ep]])
    for reg,w in lv.groupby('region'):
        q=w.set_index('stratum').ratio_6S_to_4S
        rows.append(['Liu',reg,'ratio','Juvenile','Mature',q.Juvenile,q.Mature,q.Mature/q.Juvenile])
    write('Regional age chemistry',pd.DataFrame(rows,columns=['study','region','endpoint','younger_stratum','older_stratum','younger_value','older_value','older_over_younger']))
def allele():
    rows=[]
    for rs,allele,interpret in [('rs4148941','A','reported NP risk-associated allele'),('rs1871452','T','reported protective allele for dorsalgia and disc disorder'),('rs4148932','C','aligned FinnGen ALT at chr10:72000036:T:C')]:
        j=json.loads((OUT/(rs+'.json')).read_bytes());loc=[m for m in j['mappings']if m['assembly_name']=='GRCh38'and m['seq_region_name']=='10' and m['strand']==1][0]
        for group in ['AFR','AMR','EAS','EUR','SAS']:
            pop='1000GENOMES:phase_3:'+group
            values=[z for z in j['populations'] if z['population']==pop]
            assert len({v['allele']for v in values})==len(values)
            assert np.isclose(sum(float(z['frequency'])for z in values),1)
            value=next(v for v in values if v['allele']==allele)
            an=sum(int(z['allele_count'])for z in values);ac=int(value['allele_count']);freq=float(value['frequency'])
            assert np.isclose(freq,ac/an)
            rows.append([rs,loc['start'],allele,group,ac,an,freq,','.join(sorted(z['allele']for z in values)),interpret])
    write('Reference allele frequencies',pd.DataFrame(rows,columns=['rsid','GRCh38_chr10_pos','counted_allele','reference_panel','allele_count','chromosomes','frequency','observed_alleles','orientation']))
if __name__=='__main__':
    OUT.mkdir(exist_ok=True);donors();allele()

