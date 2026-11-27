"""Aggregate three physically phased Phase 3 reference markers from a public indexed VCF."""
from pathlib import Path
import gzip,io,struct,zlib,itertools
import requests,numpy as np,pandas as pd
from age_bridge import OUT,write
from collections import Counter
PREFIX='https://1000genomes.s3.amazonaws.com/release/20130502/'
VCF='ALL.chr10.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz'
IDS=['rs4148932','rs4148941','rs1871452'];ALLELES=['C','A','A']
def fetch(url,span=None):
    if span:url+='?part='+str(span[0])
    h={'Range':f'bytes={span[0]}-{span[1]}'}if span else {}
    with requests.get(url,headers=h,stream=True,timeout=(8,20))as r:
        r.raise_for_status()
        if span:
            assert r.status_code==206 and r.headers.get('Content-Range','').startswith(f'bytes {span[0]}-'),r.headers.get('Content-Range')
        out=bytearray()
        for data in r.iter_content(65536):
            out.extend(data)
            if len(out)>15_000_000:raise ValueError('Public range exceeds bounded slice')
        return bytes(out)
def linear_index(tbi):
    inp=io.BytesIO(gzip.decompress(tbi));assert inp.read(4)==b'TBI\x01'
    def ii():return struct.unpack('<i',inp.read(4))[0]
    nr,fmt,seq,beg,end,meta,skip,ln=struct.unpack('<8i',inp.read(32));names=inp.read(ln).rstrip(b'\x00').decode().split('\x00')
    for name in names:
        for _ in range(ii()):inp.read(4);inp.seek(16*ii(),1)
        n=ii();data=struct.unpack('<'+str(n)+'Q',inp.read(8*n))
        if name=='10':return data
    raise ValueError('chromosome absent from index')
def inflate(data):
    out=bytearray();i=0
    while i+18<=len(data):
        assert data[i:i+2]==b'\x1f\x8b'
        k=struct.unpack_from('<H',data,i+16)[0]+1
        if i+k>len(data):break
        out.extend(gzip.decompress(data[i:i+k]));i+=k
    return out.decode()
def run():
    tbi=fetch(PREFIX+VCF+'.tbi');ix=linear_index(tbi)
    # Broad GRCh37 interval around the archived GRCh37 anchor (rs4148932, 73,759,794).
    start=73740000;end=73795000;off=ix[start>>14]>>16;stop=ix[(end>>14)+2]>>16
    block=inflate(fetch(PREFIX+VCF,(off,stop+65535)))
    h=inflate(fetch(PREFIX+VCF,(0,196607)))
    samples=next(l for l in h.splitlines()if l.startswith('#CHROM')).split('\t')[9:];assert len(samples)==len(set(samples))==2504
    pf=pd.read_csv(io.BytesIO(fetch(PREFIX+'integrated_call_samples_v3.20130502.ALL.panel')),sep='\t').set_index('sample').loc[samples]
    wanted={}
    for line in block.splitlines():
        cols=line.split('\t')
        if len(cols)!=9+len(samples)or cols[2] not in IDS:continue
        assert cols[0]=='10' and cols[8]=='GT'
        alleles=[cols[3],*cols[4].split(',')];calls=[v.split('|')for v in cols[9:]];assert all(len(v)==2 and '.'not in v for v in calls)
        code=alleles.index(ALLELES[IDS.index(cols[2])]);wanted[cols[2]]=(np.asarray(calls,dtype=int)==code).astype(int)
    assert set(wanted)==set(IDS)
    refs=pd.read_csv(OUT/'Reference allele frequencies.tsv',sep='\t').set_index(['reference_panel','rsid'])
    hap=[];ld=[];geno=[]
    for group in ['AFR','AMR','EAS','EUR','SAS']:
        mask=pf.super_pop.to_numpy()==group;X=np.column_stack([wanted[rs][mask].reshape(-1)for rs in IDS]);n=len(X)
        for i,rs in enumerate(IDS):
            counts_per_person=np.bincount(wanted[rs][mask].sum(axis=1),minlength=3)
            geno.extend([group,rs,ALLELES[i],j,int(value),int(mask.sum())]for j,value in enumerate(counts_per_person))
            row=refs.loc[group,rs];expected=row.allele_count if row.counted_allele==ALLELES[i]else row.chromosomes-row.allele_count
            assert n==row.chromosomes and X[:,i].sum()==expected,(rs,group)
        counts=Counter(map(tuple,X))
        for pattern in itertools.product([0,1],repeat=3):hap.append([group,*pattern,counts[pattern],n,counts[pattern]/n])
        for i,j in itertools.combinations(range(3),2):
            rr=np.corrcoef(X[:,i],X[:,j])[0,1];ld.append([group,IDS[i],ALLELES[i],IDS[j],ALLELES[j],n,rr,rr*rr])
    write('Phased reference haplotypes',pd.DataFrame(hap,columns=['reference_panel','rs4148932_C','rs4148941_A','rs1871452_A','haplotype_count','chromosomes','frequency']))
    write('Reference genotype dosages',pd.DataFrame(geno,columns=['reference_panel','rsid','counted_allele','dosage','individuals','panel_size']))
    write('Reference marker LD',pd.DataFrame(ld,columns=['reference_panel','variant_1','allele_1','variant_2','allele_2','chromosomes','signed_r','r_squared']))
if __name__=='__main__':run()

