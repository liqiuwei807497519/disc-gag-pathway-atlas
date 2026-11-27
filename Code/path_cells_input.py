"""Deterministic, donor-capped sampling of public anatomically sourced human NP cells."""
import gzip,hashlib,os
from pathlib import Path
import numpy as np,pandas as pd
import scipy.io as sio,scipy.sparse as sp
try:
    from threadpoolctl import threadpool_limits
except ImportError:
    from contextlib import nullcontext
    from scipy.io import _fast_matrix_market
    _fast_matrix_market.PARALLELISM=2
    def threadpool_limits(n):return nullcontext()

from pathway_inputs import W,SRC,ROOT
BASE=Path(os.environ.get('NP_RAW','public_np_matrices'))
DATA=W/'cells'
# Marker definitions are independent of GWAS ranking; all gating/annotation/holdout genes are removed from scDRS signatures.
PROGRAMS={'Matrix cartilage':'COL2A1 COMP MATN3 HAPLN1 ACAN SOX9','Fibrotic matrix':'COL1A1 COL1A2 COL3A1 POSTN CTHRC1 COL5A1','Inflammatory stress':'IL6 CXCL8 CCL2 PTGS2 NFKBIA TNFAIP3','Cycling':'MKI67 TOP2A UBE2C CDC20 CENPF BIRC5','Hypertrophic':'COL10A1 ALPL IBSP SPP1 RUNX2 MMP13'}
HOLD={'Matrix cartilage':'MIA COL9A2 CILP','Fibrotic matrix':'FN1 SPARC COL6A3','Inflammatory stress':'CXCL2 ICAM1 CCL20','Cycling':'TK1 CDK1 STMN1','Hypertrophic':'MEF2C IHH S100A1'}
POS='ACAN COL2A1 COMP SOX9 KRT19 CA12 MIA COL9A2 CILP COL1A1 COL1A2 COL3A1 DCN LUM FMOD PRELP'.split()
NEG='PTPRC TYROBP LST1 FCER1G CD3D MS4A1 PECAM1 VWF CLDN5 RGS5 MCAM'.split()
def readline(path):
    with (gzip.open(path,'rt',encoding='utf8')if str(path).endswith('.gz')else open(path,encoding='utf8'))as f:return [l.strip().split('\t')for l in f]
def seed(tag):return int(hashlib.sha256(tag.encode()).hexdigest()[:8],16)
def sparse_sample(mat,bc,feat,donor):
    rng=np.random.default_rng(seed(donor));perm=rng.choice(mat.shape[0],min(2200,mat.shape[0]),replace=False);x=mat[np.sort(perm)].tocsr();bc=np.array(bc)[np.sort(perm)]
    n=np.asarray(x.sum(axis=1)).ravel();det=x.getnnz(axis=1);mt=np.array([str(v).upper().startswith('MT-')for v in feat])
    frac=np.asarray(x[:,mt].sum(axis=1)).ravel()/np.maximum(n,1)
    ok=(n>=1000)&(det>=500)&(frac<.20);ind=np.flatnonzero(ok)
    if len(ind)>800:ind=np.sort(rng.choice(ind,size=800,replace=False))
    x=x[ind].astype('float32').tocsr();obs=pd.DataFrame({'barcode':bc[ind],'donor':donor,'library_size':n[ind],'detected':det[ind],'mt_fraction':frac[ind]})
    return x,obs
def collapse(x,genes):
    ids,idx=np.unique(genes,return_inverse=True)
    proj=sp.csr_matrix((np.ones(len(idx),dtype='float32'),(np.arange(len(idx)),idx)),shape=(len(idx),len(ids)))
    return (x@proj).tocsr(),ids
def load_mtx(p,donor):
    if p.name=='matrix.mtx':gf=p.parent/'genes.tsv';bf=p.parent/'barcodes.tsv'
    else:gf=Path(str(p).replace('matrix.mtx.gz','features.tsv.gz'));bf=Path(str(p).replace('matrix.mtx.gz','barcodes.tsv.gz'))
    feat=[g[1] if len(g)>1 else g[0]for g in readline(gf)];bc=[s[0]for s in readline(bf)]
    if p.name=='matrix.mtx':
        # Read only the deterministic cell sample from the original, row-ordered text matrix.
        rng=np.random.default_rng(seed(donor));ii=np.sort(rng.choice(len(bc),min(2200,len(bc)),replace=False));remap=np.full(len(bc),-1,dtype='int32');remap[ii]=np.arange(len(ii))
        rr=[];cc=[];vv=[];lines=0
        with p.open('rb')as f:
            while True:
                line=f.readline();lines+=1
                if not line.startswith(b'%'):break
        declared=int(line.split()[2]);entries=0
        with p.open('rb')as f:
            for _ in range(lines):f.readline()
            while True:
                raw=f.read(4*1024**2)
                if not raw:break
                raw+=f.readline();vals=np.fromstring(raw,sep=' ',dtype=np.int32).reshape(-1,3);entries+=len(vals)
                assert vals[:,0].min()>=1 and vals[:,0].max()<=len(feat) and vals[:,1].min()>=1 and vals[:,1].max()<=len(bc)
                new=remap[vals[:,1]-1];ok=new>=0
                rr.append(new[ok]);cc.append(vals[ok,0]-1);vv.append(vals[ok,2])
        assert entries==declared,(p,entries,declared)
        m=sp.csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(ii),len(feat)))
        bc=np.array(bc)[ii].tolist()
    else:
        with gzip.open(p,'rb')as f,threadpool_limits(2):m=sio.mmread(f).T.tocsr()
    m.eliminate_zeros();assert m.shape==(len(bc),len(feat))and m.data.min()>=0
    x,obs=sparse_sample(m,bc,feat,donor);x,gs=collapse(x,feat)
    return x,gs,obs
def prepare(cohort):
    inputs=BASE/'_work'/cohort;meta=pd.read_csv(ROOT/'Source/Expanded inputs/donor metadata.tsv.gz',sep='\t')
    catalog=meta.loc[meta.cohort==cohort,'donor'].tolist()
    items=[]
    if cohort=='GSE165722':
        for file in sorted((W/cohort).glob('*.counts.tsv.gz')):
            sample=file.name.split('_')[1].split('.')[0]
            if sample not in catalog:continue
            with gzip.open(file,'rt')as f:
                b=f.readline().rstrip().split('\t')[1:];rng=np.random.default_rng(seed(sample+'initial'));ii=np.sort(rng.choice(len(b),min(2200,len(b)),replace=False));gs=[];blocks=[];chunk=[]
                for line in f:
                    sym,_,values=line.partition('\t');xs=np.fromstring(values,sep='\t',dtype=np.int32);assert len(xs)==len(b) and xs.min()>=0
                    gs.append(sym);chunk.append(xs[ii])
                    if len(chunk)>=256:blocks.append(sp.csr_matrix(np.asarray(chunk)));chunk=[]
                if chunk:blocks.append(sp.csr_matrix(np.asarray(chunk)))
                mat=sp.vstack(blocks).T.tocsr();x,o=sparse_sample(mat,np.array(b)[ii],gs,sample);x,g=collapse(x,gs);items.append((x,g,o))
    elif cohort=='GSE153066':
        fn=BASE/cohort/(cohort+'_AllSample.counts.tsv.gz')
        with gzip.open(fn,'rt') as f:header=f.readline().strip().split('\t')
        cells=np.array(header[1:]);donors=np.array([b.split('_')[0] for b in cells]);use=[]
        for dn in sorted(set(donors)&set(catalog)):
            sel=np.flatnonzero(donors==dn);rng=np.random.default_rng(seed(dn+'raw'));use.extend(rng.choice(sel,min(2200,len(sel)),replace=False))
        use=np.sort(use);cols=np.r_[0,use+1].tolist();blocks=[];genes=[]
        for df in pd.read_csv(fn,sep='\t',usecols=cols,chunksize=80):
            genes.extend(df.iloc[:,0].astype(str));blocks.append(sp.csr_matrix(df.iloc[:,1:].to_numpy('float32')))
        matrix=sp.vstack(blocks).T.tocsr();bc=cells[use];dn=donors[use]
        for donor in sorted(set(dn)):
            ok=dn==donor;x,o=sparse_sample(matrix[ok],bc[ok],genes,donor);x,g=collapse(x,genes);items.append((x,g,o))
    else:
        files=list(inputs.glob('*NP*matrix.mtx.gz')if cohort=='GSE230809'else inputs.glob('*matrix.mtx.gz') if cohort=='GSE244889'else inputs.glob('NP*/matrix.mtx'))
        for f in sorted(files):
            donor=f.parent.name if cohort=='GSE251686'else f.name.split('_')[0]
            if cohort in ['GSE230809','GSE244889']and donor not in catalog:continue
            if cohort=="GSE251686" and donor=="NP3":
                # The official deposited matrix also contains binary NULs in the numeric stream.
                continue
            items.append(load_mtx(f,donor))
    assemble(cohort,items)
def assemble(cohort,items):
    assert items,(cohort,'no data')
    genes=sorted(set.intersection(*[set(item[1])for item in items]));items=[(x[:,pd.Index(g).get_indexer(genes)],g,m)for x,g,m in items]
    x=sp.vstack([v[0]for v in items]).tocsr();m=pd.concat([v[2]for v in items],ignore_index=True)
    # Matrix/lineage gate excludes immune/vascular cells before assigning any expression state.
    cols=pd.Index(genes);defidx=lambda g:cols.get_indexer([z for z in g if z in cols])
    keep=(x[:,defidx(POS)].getnnz(axis=1)>=2)&(x[:,defidx(NEG)].getnnz(axis=1)<2)
    x=x[keep];m=m[keep].reset_index(drop=True);norm=x.multiply(1e4/m.library_size.to_numpy()[:,None]).tocsr();norm.data=np.log1p(norm.data)
    scores=[];count=[]
    for state,markers in PROGRAMS.items():
        ii=defidx(markers.split());v=norm[:,ii].toarray();med=v.mean(axis=0);sd=v.std(axis=0);scores.append(((v-med)/np.maximum(sd,.25)).mean(axis=1));count.append((v>0).sum(1))
        hv=norm[:,defidx(HOLD[state].split())].mean(axis=1);m['heldout_'+state]=np.asarray(hv).ravel()
    scores=np.array(scores).T;count=np.array(count).T;ix=np.argsort(scores,axis=1);first=ix[:,-1]
    m['state']=np.array(list(PROGRAMS))[first];m['margin']=np.take_along_axis(scores,ix[:,-1:],axis=1).ravel()-np.take_along_axis(scores,ix[:,-2:-1],axis=1).ravel()
    m.loc[(m.margin<.12)|(count[np.arange(len(m)),first]<2),'state']='Unassigned'
    d=DATA/cohort;d.mkdir(parents=True,exist_ok=True);sp.save_npz(d/'X.npz',x);pd.Series(genes).to_csv(d/'genes.txt',index=False,header=False);m.to_csv(d/'obs.tsv',sep='\t',index=False)
    (d/'excluded_markers.txt').write_text('\n'.join(sorted(set(POS+NEG+' '.join([*PROGRAMS.values(),*HOLD.values()]).split()))))
    print(cohort,x.shape,m.donor.nunique(),m.state.value_counts().to_dict(),flush=True)
if __name__=='__main__':
    import sys
    for n in sys.argv[1:]:prepare(n)

