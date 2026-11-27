"""Two additional published cohorts from the validated RNA assay, with source cell labels."""
from atlas_xdr import load
from path_cells_input import assemble,collapse,sparse_sample
from pathway_inputs import W,SRC,ROOT
from pathlib import Path
import numpy as np,pandas as pd,json,sys
from scipy import sparse
def run(xdr):
    f,b,inds,ptr,val,genes,meta=load(xdr);print('Public RNA dimensions',len(genes),len(meta),len(inds),flush=True)
    authors={'ChonNP','RegNP','FibroNP','ProgNP','CyclingNP'}
    design=pd.read_csv(ROOT/'Source/Expanded inputs/donor metadata.tsv.gz',sep='\t')
    for study,co in [('Han','CNP0002664'),('Wang','PRJCA014236')]:
        allowed={x.upper()for x in design.loc[design.cohort==co,'donor']};sub=meta[(meta.Study==study)&(meta.Age>=18)&meta['orig.ident'].str.upper().isin(allowed)].copy()
        conflict=sub.groupby('Patient').Age.nunique();bad=set(conflict.index[conflict>1]);sub=sub[~sub.Patient.isin(bad)]
        items=[]
        for patient,rows in sub.groupby('Patient'):
            donor=rows['orig.ident'].iloc[0];idx=meta.index.get_indexer(rows.index)
            rng=np.random.default_rng(271127+sum(map(ord,str(donor))));ix=np.sort(rng.choice(idx,min(2200,len(idx)),replace=False))
            jptr=np.r_[0,np.cumsum(ptr[ix+1].astype('int64')-ptr[ix].astype('int64'))]
            sizes=int(jptr[-1]);jj=np.empty(sizes,dtype=np.int32);ss=np.empty(sizes,dtype=np.float32)
            for k,col in enumerate(ix):
                lo,hi=int(ptr[col]),int(ptr[col+1]);jj[jptr[k]:jptr[k+1]]=inds[lo:hi];ss[jptr[k]:jptr[k+1]]=val[lo:hi]
            assert np.all(ss>=0)&np.all(ss==np.floor(ss))
            m=sparse.csr_matrix((ss,jj,jptr),shape=(len(ix),len(genes)))
            measured=np.asarray(m.sum(axis=1)).ravel()
            np.testing.assert_allclose(measured,meta.iloc[ix].nCount_RNA,rtol=0,atol=.1)
            x,obs=sparse_sample(m,meta.index[ix].to_numpy(),genes,donor);x,g=collapse(x,genes)
            obs['author_state']=meta.loc[obs.barcode,'cell.type'].where(lambda z:z.isin(authors),'Unassigned').to_numpy()
            items.append((x,g,obs))
        assemble(co,items);print('Excluded conflicts',study,bad,flush=True)
    # Register source labels for the existing Tu cohort by exact barcode+sample; never count it twice.
    p=W/'cells/GSE165722/obs.tsv';o=pd.read_csv(p,sep='\t');keys=o.barcode.astype(str)+'_'+o.donor
    labels=meta.loc[meta.Study=='Tu','cell.type'].reindex(keys)
    o['author_state']=labels.where(labels.isin(authors),'Unassigned').to_numpy();o.to_csv(p,sep='\t',index=False)
    print('Tu annotation matches',labels.notna().sum(),len(labels),flush=True)
if __name__=='__main__':run(sys.argv[1])

