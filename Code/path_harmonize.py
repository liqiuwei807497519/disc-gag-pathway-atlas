"""Exact same-chromosome lifted position, alleles and rsID; keep all large-region GWAS statistics for coloc."""
from pathway_inputs import *
from Bio import bgzf
from collections import defaultdict
import io,gzip
TISSUES=['eQTLGen','Muscle_Skeletal','Nerve_Tibial','Cells_Cultured_fibroblasts','Whole_Blood']
EC=['chr','rs','gd','bp37','a1','a2','eqtl_af']
def chains():
    blocks=defaultdict(list)
    with gzip.open(W/'chain.data','rt')as f:
        for line in f:
            v=line.split()
            if not v:continue
            if v[0]=='chain':
                _,_,t,_,st,x,_,q,qs,orient,y,_,_=v;x=int(x);y=int(y);qs=int(qs);allow=t==q and t[3:].isdigit() and st=='+'
            else:
                n=int(v[0])
                if allow:blocks[int(t[3:])].append((x,x+n,y,orient,qs))
                if len(v)==3:x+=n+int(v[1]);y+=n+int(v[2])
    return blocks
def lift(df,blocks):
    out=[]
    for chrom,g in df.groupby('chr'):
        g=g.sort_values('bp37').copy();p=g.bp37.to_numpy(dtype='int64')-1;loc=np.full(len(g),-1,dtype='int64');orient=np.full(len(g),'?');hit=np.zeros(len(g),dtype='int16')
        for lo,hi,y,ori,qs in blocks.get(chrom,[]):
            i,j=np.searchsorted(p,[lo,hi])
            if j==i:continue
            dst=p[i:j]-lo+y
            loc[i:j]=dst+1 if ori=='+' else qs-dst;orient[i:j]=ori;hit[i:j]+=1
        g['bp38']=loc;g['chain_strand']=orient;g['lift_hits']=hit;out.append(g)
    return pd.concat(out,ignore_index=True)
def index():
    stream=io.BytesIO(gzip.decompress((W/'tbi.data').read_bytes()));assert stream.read(4)==b'TBI\x01'
    def integer():return struct.unpack('<i',stream.read(4))[0]
    *_,n=struct.unpack('<8i',stream.read(32));names=stream.read(n).decode().rstrip('\x00').split('\x00');d={}
    for name in names:
        for _ in range(integer()):stream.read(4);stream.seek(16*integer(),1)
        n=integer();d[name]=np.frombuffer(stream.read(8*n),dtype='<u8')
    return d
def region_gwas(intervals):
    idx=index();rows=[];seen=set();fn=W/'finngen_R13_M13_INTERVERTEB.gz'
    with bgzf.BgzfReader(str(fn),'rb',max_cache=32)as f:
        header=f.readline().decode().strip().lstrip('#').split('\t')
        for chrom,lo,hi in intervals:
            key=str(chrom);arr=idx[key];b=max(0,(lo-1)>>14)
            if b>=len(arr):continue
            off=int(arr[b])
            if off==0:
                while b>0 and off==0:b-=1;off=int(arr[b])
            f.seek(off)
            while True:
                line=f.readline()
                if not line:break
                if line.startswith(b'#'):continue
                v=line.rstrip().split(b'\t');c=v[0].decode();pos=int(v[1])
                if c!=key:
                    if c.isdigit()and int(c)<chrom:continue
                    break
                if pos>hi:break
                if pos>=lo:rows.append(v)
    d=pd.DataFrame(rows,columns=header)
    for col in d:d[col]=d[col].str.decode("utf8")
    d=d[['chrom','pos','ref','alt','rsids','pval','beta','sebeta','af_alt']].rename(columns={'chrom':'chr','pos':'bp38','rsids':'rs_orig','pval':'p','sebeta':'se'})
    for c in ['chr','bp38','p','beta','se','af_alt']:d[c]=pd.to_numeric(d[c],errors='coerce')
    return d.drop_duplicates(['chr','bp38','ref','alt'])
def main():
    if not (W/'eQTLGen/qtl.esi').exists():raise FileNotFoundError('Create pathway probe extracts first')
    include=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t');wanted=set(include.ensembl.dropna())|set(include.gene)
    probe=[];blocks=chains()
    for tissue in TISSUES:
        tmp=pd.read_csv(W/tissue/'qtl.epi',sep='\t',header=None,names=['chr','probe','gd','bp37','gene','strand']);tmp['tissue']=tissue;probe.append(tmp)
    epi=lift(pd.concat(probe).drop_duplicates(['tissue','probe']),blocks);epi.to_csv(W/'probes.tsv',sep='\t',index=False)
    raw=[]
    for ch,v in epi[epi.lift_hits==1].groupby('chr'):
        intervals=sorted([(max(1,x-1050000),x+1050000)for x in v.bp38])
        merged=[]
        for a,b in intervals:
            if merged and a<=merged[-1][1]:merged[-1][1]=max(b,merged[-1][1])
            else:merged.append([a,b])
        raw.extend((int(ch),a,b)for a,b in merged)
    print('GWAS windows',len(raw),sum(b-a for _,a,b in raw),flush=True)
    g=region_gwas(raw);g.to_csv(W/'regional_GWAS.tsv.gz',sep='\t',index=False);print('Regional variants',len(g),flush=True)
    g=g.assign(rs=g.rs_orig.fillna('').str.split('[;,]')).explode('rs');g=g[g.rs.str.match(r'^rs\d+$',na=False)&(g.ref.str.len()==1)&(g.alt.str.len()==1)&(g.se>0)&g.af_alt.between(.01,.99)].copy()
    ma=[]
    for tissue in TISSUES:
        eq=pd.read_csv(W/tissue/'qtl.esi',sep='\t',header=None,names=EC);eq['row']=np.arange(len(eq));eq=lift(eq,blocks);q=eq[eq.lift_hits==1].merge(g,on=['chr','bp38','rs'])
        for key in ['a1','a2']:
            q[key+'38']=np.where(q.chain_strand=='+',q[key],q[key].str.translate(str.maketrans('ACGT','TGCA')))
        direct=(q.a138==q.alt)&(q.a238==q.ref);rev=(q.a138==q.ref)&(q.a238==q.alt);pal=(q.ref+q.alt).isin(['AT','TA','GC','CG'])
        q=q[(direct|rev)&~pal].copy();q['orientation']=np.where(q.a138==q.alt,1,-1);q['freq_gwas_a1']=np.where(q.orientation==1,q.af_alt,1-q.af_alt)
        q=q[q.eqtl_af.isna()|(abs(q.eqtl_af-q.freq_gwas_a1)<=.2)]
        q=q[~q.rs.duplicated(keep=False)].sort_values('row');q.to_csv(W/tissue/'harmonized.tsv.gz',sep='\t',index=False)
        # Provide effect and frequency in hg19-reference alleles to the native program.
        ma.append(pd.DataFrame({'SNP':q.rs,'A1':q.a1,'A2':q.a2,'freq':q.freq_gwas_a1,'b':q.beta*q.orientation,'se':q.se,'p':q.p,'N':401038}))
        print(tissue,len(q),flush=True)
    m=pd.concat(ma).drop_duplicates('SNP');m.to_csv(W/'IDD.ma',sep='\t',index=False);m.SNP.to_csv(W/'ids.txt',index=False,header=False)
if __name__=='__main__':main()

