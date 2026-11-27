"""Use dense joint cis-eQTL inputs for independent SMR/HEIDI in GRCh38."""
from pathway_inputs import *
from path_joint_regions import CODES
from path_harmonize import lift,chains
from path_smr import command
def main():
    root=W/'joint_SMR';root.mkdir(exist_ok=True)
    meta=pd.read_csv(SRC/'Regional windows GRCh38.tsv',sep='\t').set_index('gene')
    blocks={code:pd.read_csv(W/(code+' joint aligned.tsv.gz'),sep='\t')for code in CODES};allv=pd.concat(blocks.values(),ignore_index=True)
    allv['key']=allv.chr.astype(str)+':'+allv.bp38.astype(str)+':'+allv.ref+':'+allv.alt
    v=allv.drop_duplicates('key').copy();rsmap=v[v.rs.str.match(r'^rs\d+$',na=False)];rsmap=rsmap[~rsmap.rs.duplicated(keep=False)]
    ref=PROJECT/'eQTL/ref/1000G_EUR/1000G_EUR';bim=pd.read_csv(str(ref)+'.bim',sep=r'\s+',header=None,names=['chr','rs','gd','bp37','olda','oldb']);bim['record']=np.arange(len(bim))
    bb=lift(bim[bim.rs.isin(rsmap.rs)&~bim.rs.duplicated(keep=False)],chains()).merge(rsmap[['rs','chr','bp38','key','ref','alt','af_alt']],on=['rs','chr','bp38']);bb=bb[bb.lift_hits==1].copy()
    for a in ['olda','oldb']:bb[a]=np.where(bb.chain_strand=='+',bb[a],bb[a].str.translate(str.maketrans('ACGT','TGCA')))
    bb=bb[((bb.olda==bb.ref)&(bb.oldb==bb.alt))|((bb.olda==bb.alt)&(bb.oldb==bb.ref))].sort_values('record')
    fam=pd.read_csv(str(ref)+'.fam',sep=r'\s+',header=None,dtype=str);subjects=pd.read_csv(W/'samples.data',sep='\t');raw=np.memmap(str(ref)+'.bed',mode='r',dtype='u1',offset=3,shape=(len(bim),(len(fam)+3)//4))
    for panel in ['FIN','EUR']:
        inds=np.flatnonzero(fam[1].isin(subjects.loc[subjects['pop'].eq('FIN') if panel=='FIN' else subjects.super_pop.eq('EUR'),'sample']))
        fam.iloc[inds].to_csv(root/(panel+'.fam'),sep='\t',header=False,index=False);selected=[]
        with (root/(panel+'.bed')).open('wb')as f:
            f.write(b'\x6c\x1b\x01')
            for i in range(0,len(bb),5000):
                q=bb.iloc[i:i+5000];x=raw[q.record.to_numpy()];codes=((x[:,inds//4]>>(2*(inds%4)))&3).astype('u1')
                af=np.nanmean(np.array([2.,np.nan,1.,0.])[codes],axis=1)/2;ok=(af>=.01)&(af<=.99)&(np.abs(af-np.where(q.olda==q.alt,q.af_alt,1-q.af_alt))<=.2);q=q[ok];selected.append(q)
                codes=np.pad(codes[ok],((0,0),(0,(-len(inds))%4)));f.write(np.bitwise_or.reduce(codes.reshape(-1,(len(inds)+3)//4,4)<<np.array([0,2,4,6],dtype='u1'),axis=2).tobytes())
        pd.concat(selected)[['chr','key','gd','bp38','olda','oldb']].to_csv(root/(panel+'.bim'),sep='\t',header=False,index=False)
    ma=pd.DataFrame(dict(SNP=v.key,A1=v.alt,A2=v.ref,freq=v.af_alt,b=v.beta,se=v.se,p=v.p,N=401038));ma.to_csv(root/'disease.ma',index=False,sep='\t')
    exe=next(p.resolve()for p in (PROJECT/'eQTL/software').rglob('smr-1.3.1-win.exe')if '__MACOSX' not in p.parts);status=[]
    for code,q in blocks.items():
        td=root/code;td.mkdir(exist_ok=True);q=q.copy();q['key']=q.chr.astype(str)+':'+q.bp38.astype(str)+':'+q.ref+':'+q.alt;q['freq']=q.ac/q.an;q=q.sort_values(['chr','bp38','key'])
        uv=q.drop_duplicates('key').copy();uv['gd']=0;uv[['chr','key','gd','bp38','alt','ref','freq']].to_csv(td/'qtl.esi',sep='\t',header=False,index=False)
        place=pd.Index(uv.key);ind=[];values=[];col=[0];probes=[]
        for gene,x in q.groupby('gene',sort=False):
            idx=place.get_indexer(x.key).astype('<u4');assert len(np.unique(idx))==len(idx) and len(x)>0
            m=meta.loc[gene];probes.append([m.chr,m.ensembl,0,round((m['min']+m['max'])/2),gene,'N'])
            ind.extend([idx,idx]);values.extend([x.qb.to_numpy('<f4'),x.qs.to_numpy('<f4')]);col.extend([col[-1]+len(idx),col[-1]+2*len(idx)])
        pd.DataFrame(probes).to_csv(td/'qtl.epi',sep='\t',header=False,index=False)
        with (td/'qtl.besd').open('wb')as f:
            np.array([3,72 if code=='QTD000519' else 69,len(uv),len(probes)]+[-9]*12,dtype='<i4').tofile(f);np.asarray([col[-1],*col],dtype='<u8').tofile(f)
            for k in ind:k.tofile(f)
            for k in values:k.tofile(f)
        for panel in ['FIN','EUR']:
            out=td/('result_'+panel);args=[exe,'--bfile',root/panel,'--gwas-summary',root/'disease.ma','--beqtl-summary',td/'qtl','--peqtl-smr','5e-8','--thread-num','2','--out',out]
            rc=command(args,out.with_suffix('.log'));f=out.with_suffix('.smr');n=len(pd.read_csv(f,sep='\t')) if f.is_file() else 0;status.append([code,panel,rc,n]);print(code,panel,rc,n,flush=True)
    put('Joint SMR status',pd.DataFrame(status,columns=['dataset','LD','exit','rows']))
if __name__=='__main__':main()

