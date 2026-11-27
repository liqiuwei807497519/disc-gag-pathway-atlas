"""Allele-set and coordinate-checked autosomal FinnGen R13 SNP P values for MAGMA."""
from pathway_inputs import *
from path_harmonize import chains,lift
def prepare():
    root=PROJECT/'eQTL/ref/1000G_EUR/1000G_EUR';q=pd.read_csv(str(root)+'.bim',sep=r'\s+',header=None,names=['chr','rs','gd','bp37','a','b']);q=q[q.chr.between(1,22)&~q.rs.duplicated(keep=False)&(q.a.str.len()==1)&(q.b.str.len()==1)]
    q=lift(q,chains());q=q[q.lift_hits==1].copy()
    for c in ['a','b']:q[c]=np.where(q.chain_strand=='+',q[c],q[c].str.translate(str.maketrans('ACGT','TGCA')))
    bychr={c:g.set_index('bp38') for c,g in q.groupby('chr')};fn=W/'r13_magma.pval'
    hits=[];counts=0
    for d in pd.read_csv(W/'finngen_R13_M13_INTERVERTEB.gz',sep='\t',usecols=['#chrom','pos','rsids','ref','alt','pval','af_alt'],dtype={'#chrom':str},chunksize=300000):
        counts+=len(d)
        for cc,sub in d.groupby('#chrom'):
            if not cc.isdigit()or int(cc)not in bychr:continue
            rr=bychr[int(cc)];v=sub[sub.pos.isin(rr.index)&sub.af_alt.between(.01,.99)].join(rr[['rs','a','b']],on='pos')
            v=v[((v.ref==v.a)&(v.alt==v.b))|((v.ref==v.b)&(v.alt==v.a))]
            exact=(v.rsids==v.rs).fillna(False)
            extra=(~exact)&v.rsids.str.contains('[;,]',na=False)
            if extra.any():exact.loc[extra]=[r in re.split('[;,]',s)for r,s in zip(v.loc[extra,'rs'],v.loc[extra,'rsids'])]
            v=v[exact & v.pval.between(0,1)];hits.append(v[['rs','pval']])
    v=pd.concat(hits);v=v[~v.rs.duplicated(keep=False)].sort_values('rs');v.pval=v.pval.clip(lower=1e-300);v.columns=['SNP','P'];v.to_csv(fn,sep='\t',index=False)
    print('GWAS',counts,'mapped',len(v),flush=True)
import re
if __name__=='__main__':prepare()

