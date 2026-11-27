"""Build reference SNP-major BEDs by subset of the original 1000 Genomes rows and samples."""
from pathway_inputs import *
from path_harmonize import TISSUES
def build():
    ld=W/'ld';ld.mkdir(exist_ok=True);prefix=PROJECT/'eQTL/ref/1000G_EUR/1000G_EUR'
    fam=pd.read_csv(str(prefix)+'.fam',sep=r'\s+',header=None,dtype=str);bim=pd.read_csv(str(prefix)+'.bim',sep=r'\s+',header=None)
    want=pd.read_csv(W/'IDD.ma',sep='\t').set_index('SNP');sel=bim[bim[1].isin(want.index)&~bim[1].duplicated(keep=False)].copy()
    mm=np.memmap(str(prefix)+'.bed',dtype='uint8',offset=3,mode='r',shape=(len(bim),(len(fam)+3)//4));assert open(str(prefix)+'.bed','rb').read(3)==b'\x6c\x1b\x01'
    dat=pd.read_csv(W/'samples.data',sep='\t');pos=fam[1].isin(dat[dat['pop']=='FIN']['sample']);counts=[]
    for panel,inds in [('FIN',np.flatnonzero(pos)),('EUR',np.arange(len(fam)))]:
        assert len(inds)==(99 if panel=='FIN'else 503)
        fam.iloc[inds].to_csv(ld/(panel+'.fam'),sep='\t',header=False,index=False);bims=[];seen=[]
        with (ld/(panel+'.bed')).open('wb')as f:
            f.write(b'\x6c\x1b\x01')
            for begin in range(0,len(sel),5000):
                b=sel.iloc[begin:begin+5000];r=mm[b.index];codes=(r[:,inds//4]>>(2*(inds%4)))&3;geno=np.array([2.,np.nan,1.,0.])[codes]
                ref_af=np.nanmean(geno,axis=1)/2;m=want.loc[b[1]]
                same=(b[4].values==m.A1.values)&(b[5].values==m.A2.values);rev=(b[5].values==m.A1.values)&(b[4].values==m.A2.values)
                exp=np.where(same,m.freq,1-m.freq);ok=(same|rev)&(ref_af>=.01)&(ref_af<=.99)&(abs(ref_af-exp)<=.20)
                codes=codes[ok].astype('uint8');padding=(-len(inds))%4
                if padding:codes=np.pad(codes,((0,0),(0,padding)),constant_values=0)
                packed=np.bitwise_or.reduce(codes.reshape(len(codes),-1,4)<<np.array([0,2,4,6],dtype='uint8'),axis=2)
                f.write(packed.astype('uint8').tobytes());bims.append(b[ok]);seen.extend(ref_af[ok])
        bb=pd.concat(bims);bb.to_csv(ld/(panel+'.bim'),sep='\t',header=False,index=False)
        counts.append((panel,len(inds),len(bb)));print(panel,len(inds),len(bb),flush=True)
        assert (ld/(panel+'.bed')).stat().st_size==3+len(bb)*((len(inds)+3)//4)
    put('LD reference sizes',pd.DataFrame(counts,columns=['panel','individuals','aligned_SNPs']))
if __name__=='__main__':build()

