"""Memory-map the public R/XDR sparse RNA-count slots and data frame, retaining original cell keys."""
import os,struct,mmap,sys
from pathlib import Path
import numpy as np,pandas as pd
from scipy import sparse
class Reader:
    def __init__(self,buf,at):self.buf=buf;self.at=at
    def i(self):
        n=struct.unpack_from('>i',self.buf,self.at)[0];self.at+=4;return n
    def read(self):
        flag=self.i();typ=flag&255;attrs=bool(flag&512);tag=bool(flag&1024);info=None
        if typ in (0,254):return (typ,None,None)
        if typ==255:return typ,flag>>8,None
        if typ==1:return typ,self.read()[1],None
        if typ==2:
            if attrs:info=self.read()
            name=self.read()[1]if tag else None;val=self.read();tail=self.read()
            return typ,[(name,val)]+(tail[1] or []),info
        if typ==9:
            n=self.i()
            if n==-1:v=None
            else:v=self.buf[self.at:self.at+n].decode('utf8',errors='strict');self.at+=n
        elif typ in (10,13,14):
            n=self.i();dt='>f8'if typ==14 else '>i4';v=np.frombuffer(self.buf,dtype=dt,count=n,offset=self.at);self.at+=n*v.itemsize
        elif typ in (16,19):
            n=self.i();v=[self.read()for _ in range(n)]
            if typ==16:v=[sys.intern(x[1])if x[1] is not None and len(x[1])<35 else x[1]for x in v]
        elif typ==238:
            meta=self.read();state=self.read();info=self.read();return typ,(meta,state),info
        else:raise ValueError((typ,hex(flag),self.at))
        if attrs:info=self.read()
        return typ,v,info
def sym(buf,name,start=0,end=None):
    b=name.encode();mark=struct.pack('>ii',0x40009,len(b))+b
    where=buf.find(mark,start,len(buf)if end is None else end);assert where>=0,(name,start,end);return where+len(mark)
def load(xdr):
    fd=open(xdr,'rb');buf=mmap.mmap(fd.fileno(),0,access=mmap.ACCESS_READ)
    assert buf[:2]==b'X\n' and struct.unpack_from('>i',buf,2)[0]==3
    ireader=Reader(buf,sym(buf,'i',0,512));i=ireader.read()[1]
    preader=Reader(buf,sym(buf,'p',ireader.at,ireader.at+100));ptr=preader.read()[1]
    dimreader=Reader(buf,sym(buf,'Dim',preader.at,preader.at+100));dim=dimreader.read()[1]
    namesreader=Reader(buf,sym(buf,'Dimnames',dimreader.at,dimreader.at+100));names=namesreader.read();genes,barcodes=[x[1]for x in names[1]]
    xr=Reader(buf,sym(buf,'x',namesreader.at,namesreader.at+150));val=xr.read()[1];assert len(ptr)==dim[1]+1 and len(i)==ptr[-1]==len(val) and len(genes)==dim[0] and len(barcodes)==dim[1]
    # The public container names its two assays RNA and mnn.reconstructed immediately ahead of meta.data.
    meta=sym(buf,'meta.data',xr.at)
    assert (struct.pack('>II',0x40009,3)+b'RNA'+struct.pack('>II',0x40009,17)+b'mnn.reconstructed') in buf[meta-290:meta]
    v=Reader(buf,meta).read();assert v[0]==19
    labels=[a[1][1]for a in v[2][1]if a[1][0]==16 and len(a[1][1])==len(v[1])][0]
    rownames=[a[1][1] for a in v[2][1]if a[1][0]==16 and len(a[1][1])==len(barcodes)][0];assert rownames==barcodes
    dd={}
    for label,(typ,values,at)in zip(labels,v[1]):
        if typ in [10,13,14]:
            val_=np.array(values,dtype='float64'if typ==14 else 'int32')
            lev=[] if at is None else [x[1]for k,x in at[1] if x[0]==16 and 'factor'not in x[1]and 'ordered'not in x[1]]
            if lev:
                assert len(lev)==1;val_=[lev[0][x-1]if 0<x<=len(lev[0]) else None for x in val_]
        elif typ==16:val_=values
        else:raise ValueError((label,typ))
        if len(val_)==len(barcodes):dd[label]=val_
    d=pd.DataFrame(dd,index=barcodes);d.index.name='atlas_cell';return fd,buf,i,ptr,val,genes,d
if __name__=='__main__':
    src=Path(sys.argv[1]);out=Path(sys.argv[2]);out.mkdir(exist_ok=True,parents=True);f,b,i,p,x,genes,d=load(src)
    print('Validated source assays',len(genes),len(d),len(x),list(d),flush=True)
    d.to_csv(out/'metadata.tsv.gz',sep='\t')
    for col in d:
        if d[col].nunique()<100:print(col,d[col].astype(str).value_counts().head(18).to_dict(),flush=True)

