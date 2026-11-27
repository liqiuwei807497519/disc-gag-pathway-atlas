"""Fetch indexed, unthresholded joint eQTL data and test the entire fixed autosomal family."""
from pathway_inputs import *
from path_harmonize import region_gwas
from path_coloc import analyze
from concurrent.futures import ThreadPoolExecutor,as_completed
import io,struct,re,requests,time
CODES={'QTD000519':'Synovium','QTD000524':'Low-grade cartilage','QTD000529':'High-grade cartilage'}
def windows():
    genes=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t');g=pd.read_csv(W/'gencode29.gz',sep='\t',header=None,usecols=[2,3,4,5,12],names=['chr','strand','start','end','gene'])
    g=g[g.chr.str.match('^chr[0-9]+$')&g.gene.isin(genes.gene)].copy();g['chr']=g.chr.str[3:].astype(int);g['tss']=np.where(g.strand=='+',g.start+1,g.end)
    g=g.groupby(['gene','chr']).tss.agg(['min','max']).reset_index();assert not g.gene.duplicated().any()
    g['lo']=(g['min']-1000000).clip(lower=1);g['hi']=g['max']+1000000;g=g.merge(genes[['gene','ensembl']],on='gene');put('Regional windows GRCh38',g)
    runs=[]
    for ch,v in g.groupby('chr'):
        for lo,hi in v[['lo','hi']].sort_values('lo').values:
            if runs and runs[-1][0]==ch and lo<=runs[-1][2]+1000:runs[-1][2]=max(runs[-1][2],int(hi))
            else:runs.append([int(ch),int(lo),int(hi)])
    return g,runs
def linear(data):
    f=io.BytesIO(gzip.decompress(data));assert f.read(4)==b'TBI\x01'
    def I():return struct.unpack('<i',f.read(4))[0]
    nr,_,_,_,_,_,_,ln=struct.unpack('<8i',f.read(32));names=f.read(ln).decode().strip('\x00').split('\x00');out={}
    for name in names:
        for _ in range(I()):f.read(4);f.seek(I()*16,1)
        n=I();out[name]=np.frombuffer(f.read(n*8),dtype='<u8')
    return out
def inflate(data):
    offset=0;out=bytearray()
    while len(data)>=offset+18:
        if data[offset:offset+2]!=b'\x1f\x8b':raise ValueError('Invalid BGZF boundary')
        size=struct.unpack_from('<H',data,offset+16)[0]+1
        if offset+size>len(data):break
        out.extend(gzip.decompress(data[offset:offset+size]));offset+=size
    return out
def fetch(args):
    code,ch,lo,hi,url,index,pattern=args;cache=W/'joint_chunks';cache.mkdir(exist_ok=True);p=cache/f'{code}_{ch}_{lo}_{hi}.tsv.gz'
    if p.exists():return p
    arr=index[str(ch)];b=min((lo-1)>>14,len(arr)-1);first=int(arr[b])>>16
    e=min((hi>>14)+2,len(arr)-1);last=(int(arr[e])>>16)+131072
    # Edge of a chromosome: use the next chromosome's first block if the linear index ends early.
    names=list(index);j=names.index(str(ch))
    if e==len(arr)-1 and j+1<len(names):last=max(last,(int(index[names[j+1]][0])>>16)+65536)
    if first==0 and b>0:
        non=arr[:b+1];non=non[non>0]
        if len(non):first=int(non[-1])>>16
    for attempt in range(4):
        try:
            with requests.get(url+'?range='+str(first),headers={'Range':f'bytes={first}-{last}'},stream=True,timeout=(10,55))as resp:
                resp.raise_for_status();assert resp.status_code==206 and resp.headers.get('Content-Range','').startswith('bytes '+str(first)+'-')
                raw=inflate(resp.content)
            matched=[m.group(0)+b'\n' for m in pattern.finditer(raw)];tmp=p.with_suffix('.partial');tmp.write_bytes(gzip.compress(b''.join(matched),compresslevel=2));tmp.replace(p);return p
        except Exception:
            if attempt==3:raise
            time.sleep(1+attempt)
def main():
    g,windows_=windows();md=pd.read_csv(W/'ftpmap.txt',sep='\t').set_index('dataset_id')
    gfile=W/'joint_all_gwas.tsv.gz'
    if not gfile.exists():region_gwas(windows_).to_csv(gfile,sep='\t',index=False)
    common=pd.read_csv(gfile,sep='\t');common=common[(common.ref.str.len()==1)&(common.alt.str.len()==1)&common.af_alt.between(.01,.99)&~(common.ref+common.alt).isin(['AT','TA','GC','CG'])&(common.se>0)]
    bychr=dict(tuple(common.groupby('chr')));pat=re.compile(b'^(?:'+b'|'.join(k.encode() for k in g.ensembl.dropna())+b')\t[^\n]*',re.M)
    for code,tissue in CODES.items():
        url=md.at[code,'ftp_path'].replace('ftp://','https://');tbi=PROJECT/(code+'.all.tsv.gz.tbi')
        if not tbi.is_file():
            tbi=W/(code+'.tbi');r=requests.get(url+'.tbi',timeout=30);r.raise_for_status();tbi.write_bytes(r.content)
        idx=linear(tbi.read_bytes());jobs=[(code,*q,url,idx,pat)for q in windows_ if str(q[0])in idx]
        print(code,'ranges',len(jobs),flush=True)
        with ThreadPoolExecutor(7)as ex:
            jobs_=[ex.submit(fetch,v)for v in jobs];files=[j.result() for j in as_completed(jobs_)]
        blocks=[];col=['trait','chr','bp38','ref','alt','variant','mac_samples','maf','p_qtl','qb','qs','type','ac','an','info','feature','ensembl','median_tpm','rs']
        for p in sorted(files):
            if p.stat().st_size<=20:continue
            try:blocks.append(pd.read_csv(p,sep='\t',names=col,header=None,compression='gzip',low_memory=False))
            except pd.errors.EmptyDataError:pass
        full=pd.concat(blocks).drop_duplicates(['trait','chr','bp38','ref','alt']);full=full[(full.trait==full.ensembl)&(full.type=='SNP')&full.maf.between(.01,.5)&(full.mac_samples>=5)&(full['info']>=.8)&(full.qs>0)&~(full.ref+full.alt).isin(['AT','TA','GC','CG'])]
        full.to_csv(W/(code+' QTL.tsv.gz'),sep='\t',index=False)
        rows=[];blocks=[]
        for rr in g.itertuples():
            x=full[(full.ensembl==rr.ensembl)&full.bp38.between(rr.lo,rr.hi)].copy();x['gene']=rr.gene;y=bychr[rr.chr];y=y[y.bp38.between(rr.lo,rr.hi)];v=x.merge(y[['chr','bp38','ref','alt','beta','se','p','af_alt']],on=['chr','bp38','ref','alt'],validate='one_to_one')
            v=v[abs(v.ac/v.an-v.af_alt)<=.2];rows.append(analyze(rr.gene,tissue,v,y,x));blocks.append(v[['gene','trait','chr','bp38','ref','alt','rs','qb','qs','p_qtl','ac','an','af_alt','beta','se','p']])
        put(code+' joint coloc',pd.DataFrame(rows));pd.concat(blocks).to_csv(W/(code+' joint aligned.tsv.gz'),sep='\t',index=False);print(code,len(full),'completed',flush=True)
if __name__=='__main__':main()

