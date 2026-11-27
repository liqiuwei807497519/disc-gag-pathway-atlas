"""Freeze source-defined pathway membership, and extract complete public cis-QTL probes."""
from pathlib import Path
import os,gzip,struct,shutil,json,hashlib
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parents[1];SRC=ROOT/'Source'/'Pathway atlas'
W=Path(os.environ.get('GAG_WORK',str(ROOT/'work')))
PROJECT=ROOT.parent
def put(name,df):df.to_csv(SRC/(name+'.tsv'),sep='\t',index=False)
def freeze():
    W.mkdir(exist_ok=True);SRC.mkdir(exist_ok=True,parents=True)
    h=pd.read_csv(W/'genes.tsv',sep='\t',dtype=str);h=h[h.status=='Approved'].set_index('symbol')
    base=set((W/'msig.txt').read_text().splitlines()[2:]);pg=set((W/'NABA_PROTEOGLYCANS.grp').read_text().splitlines()[2:])
    imports={f.stem:set(f.read_text().splitlines()[2:])for f in W.glob('REACTOME*.grp')}
    kera={h.loc[h.entrez_id==x.split('hsa:')[1].strip()].index[0] for x in (W/'kegg_kera.data').read_text().splitlines() if 'hsa:' in x}
    extension={'SLC13A1','SULF1','SULF2','EXTL1','CHSY3','CSPG4','SPOCK1','SPOCK2','SPOCK3','PRG4','TGFBR3','COL9A1','COL12A1','COL15A1','COL18A1','GPC1','GPC2','GPC3','GPC4','GPC5','GPC6','SDC1','SDC2','SDC3','SDC4'}
    genes=sorted(base|pg|kera|extension|set().union(*imports.values()))
    groups={'Sulfate supply / PAPS':'SLC13A1 SLC26A1 SLC26A2 SLC26A11 PAPSS1 PAPSS2 SLC35B2 SLC35B3','Linker':'XYLT1 XYLT2 B4GALT7 B3GALT6 B3GAT3 FAM20B PXYLP1','Turnover / desulfation':'SULF1 SULF2 ARSB GALNS GNS IDS SGSH IDUA NAGLU GLB1 GUSB HGSNAT HEXA HEXB HYAL1 HYAL2 HYAL3 HYAL4 SPAM1 HPSE HPSE2 CEMIP','Sulfate placement':'CHST1 CHST2 CHST3 CHST5 CHST6 CHST7 CHST9 CHST11 CHST12 CHST13 CHST14 CHST15 UST','CS/DS assembly':'CHSY1 CHSY3 CHPF CHPF2 CSGALNACT1 CSGALNACT2 DSE DSEL','HS assembly':'EXT1 EXT2 EXTL1 EXTL2 EXTL3 GLCE'}
    rows=[]
    for gene in genes:
        assert gene in h.index,gene
        row=h.loc[gene];module=next((k for k,v in groups.items() if gene in v.split()),None)
        if not module:
            if gene.startswith(('HS2ST','HS3ST','HS6ST','NDST')):module='Sulfate placement'
            elif gene in pg or gene.startswith(('GPC','SDC'))or gene in {'AGRN','TGFBR3','CSPG4','CSPG5','COL9A1','COL12A1','COL15A1','COL18A1'}:module='Core / matrix'
            elif gene in kera:module='Keratan synthesis'
            elif gene.startswith('HAS'):module='Hyaluronan synthesis'
            else:module='Other GAG pathway'
        rows.append([gene,row.ensembl_gene_id,row.entrez_id,module,gene in base,gene in pg,gene in kera,gene in extension,'|'.join(k for k,v in imports.items()if gene in v)])
    df=pd.DataFrame(rows,columns=['gene','ensembl','entrez','module','Reactome_GAG','NABA_proteoglycans','KEGG_00533','explicit_extension','Reactome_subsets']);put('Frozen pathway genes',df)
    h[['ensembl_gene_id','entrez_id']].rename_axis('symbol').reset_index().dropna(subset=['entrez_id']).to_csv(W/'idmap.tsv',index=False,sep='\t')
    for name in ['decode_idd.genes.out']:
        p=Path(os.environ.get('NP_REFERENCE','reference'))/('data/magma'if name.startswith('gene')else'scdrs_work')/name
        if p.exists():
            d=pd.read_csv(p,sep=r'\s+',dtype={'GENE':str});v=d.merge(h[['entrez_id']].reset_index(),left_on='GENE',right_on='entrez_id');v=v.sort_values(['ZSTAT','symbol'],ascending=[False,True]).drop_duplicates('symbol');v[['symbol','GENE','CHR','START','STOP','NSNPS','N','ZSTAT','P']].to_csv(SRC/('MAGMA '+('deCODE'if name.startswith('decode')else'archived FinnGen')+'.tsv.gz'),sep='\t',index=False)
    return df
def besd(prefix,wanted,dest):
    prefix=str(prefix);epi=pd.read_csv(prefix+'.epi',sep=r'\s+',header=None,dtype=str)
    sel=epi.index[epi[1].str.split('.').str[0].isin(wanted)|epi[4].isin(wanted)]
    if not len(sel):return
    records=[];needed=[]
    with open(prefix+'.besd','rb')as f:
        head=np.fromfile(f,dtype='<i4',count=16);assert head[0]==3,(prefix,head)
        valN=int(np.fromfile(f,dtype='<u8',count=1)[0]);cols=np.fromfile(f,dtype='<u8',count=2*len(epi)+1).astype('int64')
        assert head[3]==len(epi) and cols[-1]==valN
        start=f.tell();vs=start+4*valN
        for ix in sel:
            lo,mid,hi=cols[2*ix:2*ix+3];n=mid-lo
            if n==0:continue
            assert hi-mid==n
            f.seek(start+4*lo);idx=np.fromfile(f,dtype='<u4',count=2*n)
            assert np.array_equal(idx[:n],idx[n:])
            f.seek(vs+4*lo);v=np.fromfile(f,dtype='<f4',count=2*n);b,se=v[:n],v[n:]
            ok=np.isfinite(b)&np.isfinite(se)&(se>0)&(b!=-9)
            if not ok.any():continue
            records.append((int(ix),idx[:n][ok],b[ok],se[ok]));needed.append(idx[:n][ok])
    if not records:return
    idx=np.unique(np.concatenate(needed));mapping=pd.Index(idx);base=0;parts=[]
    for block in pd.read_csv(prefix+'.esi',sep=r'\s+',header=None,chunksize=300000,low_memory=False):
        sub=idx[(idx>=base)&(idx<base+len(block))]
        if len(sub):parts.append(block.loc[sub].copy())
        base+=len(block)
    esi=pd.concat(parts).sort_index();assert np.array_equal(esi.index,idx)
    dest=Path(dest);dest.mkdir(exist_ok=True);prefix2=dest/'qtl'
    esi.to_csv(str(prefix2)+'.esi',sep='\t',header=False,index=False,na_rep='NA');epi.loc[[v[0]for v in records]].to_csv(str(prefix2)+'.epi',sep='\t',header=False,index=False)
    col=[0];rs=[];values=[]
    for _,ids,b,se in records:
        ix=mapping.get_indexer(ids).astype('<u4');rs.extend([ix,ix]);values.extend([b,se]);col.extend([col[-1]+len(ix),col[-1]+2*len(ix)])
    with open(str(prefix2)+'.besd','wb')as f:
        header=head.copy();header[2:4]=[len(esi),len(records)];header.tofile(f);np.array([col[-1]],'<u8').tofile(f);np.array(col,'<u8').tofile(f)
        for el in rs:el.tofile(f)
        for el in values:el.tofile(f)
    print(dest.name,len(records),len(esi),col[-1]//2,flush=True)
def main():
    genes=freeze();wanted=set(genes.ensembl.dropna())|set(genes.gene);Q=PROJECT/'eQTL/eqtl';blood=next((Q/'eQTLGen_cis').glob('*.besd'))
    besd(blood.with_suffix(''),wanted,W/'eQTLGen')
    for name in ['Muscle_Skeletal','Nerve_Tibial','Cells_Cultured_fibroblasts','Whole_Blood']:
        a=list(Q.rglob(name+'.lite.besd'))
        if a:besd(a[0].with_suffix(''),wanted,W/name)
if __name__=='__main__':main()

