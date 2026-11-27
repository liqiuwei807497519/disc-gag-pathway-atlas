"""Build same-allele Finnish LD tracks from local 1000 Genomes reference panels used in SMR."""
from pathlib import Path
import numpy as np,pandas as pd
from edition_panels import read,ED
def build(work):
    regions=read('Pathway atlas/Regional focal variants.tsv.gz')
    selected=read('Pathway atlas/Colocalization full family.tsv').query('H4>.8')
    rows=[]
    for model in selected.itertuples():
        v=regions[(regions.gene==model.gene)&(regions.tissue==model.tissue)].copy()
        base=work/('ld' if model.tissue=='eQTLGen' else 'joint_SMR')/'FIN'
        b=pd.read_csv(base.with_suffix('.bim'),sep=r'\s+',names=['chrom','id','cM','bp','a','b'])
        n=sum(1 for line in base.with_suffix('.fam').open()); step=(n+3)//4
        v['id']=v.rs if model.tissue=='eQTLGen' else v.chr.astype(str)+':'+v.bp38.astype(str)+':'+v.ref+':'+v.alt
        idx={str(r.id):(int(r.Index),{r.a,r.b})for r in b.itertuples()}
        with base.with_suffix('.bed').open('rb')as f:
            assert f.read(3)==bytes([0x6c,0x1b,1])
            def dosage(row):
                if row.id not in idx:return
                j,als=idx[row.id]
                if {row.ref,row.alt}!=als:return
                f.seek(3+step*j);byt=np.frombuffer(f.read(step),dtype=np.uint8)
                codes=((byt[:,None]>>np.array([0,2,4,6]))&3).reshape(-1)[:n]
                return np.array([0.,np.nan,1.,2.])[codes]
            hits=v[v.rs==model.shared_lead];assert len(hits)==1
            leader=dosage(next(hits.itertuples()))
            for r in v.itertuples():
                geno=dosage(r);rv=np.nan
                if geno is not None and leader is not None:
                    ok=np.isfinite(geno)&np.isfinite(leader)
                    if ok.sum()>=90 and np.std(geno[ok]) and np.std(leader[ok]):rv=np.corrcoef(geno[ok],leader[ok])[0,1]**2
                rows.append((model.gene,model.tissue,r.rs,r.bp38,r.ref,r.alt,model.shared_lead,rv,n))
    out=pd.DataFrame(rows,columns=['gene','tissue','rs','bp38','ref','alt','lead','Finnish_r2','reference_n'])
    out.to_csv(ED/'Regional LD.tsv.gz',sep='\t',index=False)
    print(out.groupby('gene').Finnish_r2.agg(['size','count']))
if __name__=='__main__':
    import sys
    build(Path(sys.argv[1]))

