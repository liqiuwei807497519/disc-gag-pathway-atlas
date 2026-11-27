"""Single-signal Wakefield coloc with complete-region coverage and shared-prior sensitivity."""
from pathway_inputs import *
from path_harmonize import EC,TISSUES
from scipy.special import logsumexp
from scipy.stats import norm
def lab(b,s,prior):
    b=np.asarray(b,float);s=np.asarray(s,float);r=prior**2/(prior**2+s*s)
    return .5*(np.log1p(-r)+r*(b/s)**2)
def posterior(x,y,p12):
    a=logsumexp(x);b=logsumexp(y);joint=logsumexp(x+y)
    pre=np.r_[-np.inf,np.logaddexp.accumulate(y)[:-1]];suf=np.r_[np.logaddexp.accumulate(y[::-1])[:-1][::-1],-np.inf]
    diff=logsumexp(x+np.logaddexp(pre,suf))
    h=np.array([0,a+np.log(1e-4),b+np.log(1e-4),diff+np.log(1e-8),joint+np.log(p12)])
    return np.exp(h-logsumexp(h))
def analyze(sym,tissue,paired,gfull,qfull):
    z=paired.dropna(subset=['beta','se','qb','qs']).copy();z=z[(z.se>0)&(z.qs>0)]
    meta=dict(gene=sym,tissue=tissue,overlap=len(z),gwas_family=len(gfull),qtl_family=len(qfull))
    if len(z)<100:return dict(**meta,status='fewer_than_100_shared')
    a=lab(z.beta,z.se,.2);b=lab(z.qb,z.qs,.15);ga=lab(gfull.beta,gfull.se,.2);eb=lab(qfull.qb,qfull.qs,.15)
    mg=min(1.,float(np.exp(logsumexp(a)-logsumexp(ga))));me=min(1.,float(np.exp(logsumexp(b)-logsumexp(eb))))
    ans=dict(**meta,GWAS_ABF_fraction=mg,QTL_ABF_fraction=me,status='coverage_pass' if min(mg,me)>=.8 else 'low_retained_mass')
    for key,p in [('sceptical',1e-6),('primary',1e-5),('higher',5e-5)]:
        h=posterior(a,b,p)
        if key=='primary':ans.update({f'H{i}':val for i,val in enumerate(h)})
        ans['H4_'+key]=h[-1]
    i=np.argmax(a+b);row=z.iloc[i];ans.update(shared_lead=str(row.get('rs',row.get('variant',''))),lead_bp38=int(row.bp38),shared_lead_conditional_probability=float(np.exp((a+b)[i]-logsumexp(a+b))),direction_product=float(np.sign(row.beta*row.qb)))
    return ans
def iterbesd(prefix):
    pr=pd.read_csv(str(prefix)+'.epi',sep=r'\s+',header=None,dtype=str)
    with open(str(prefix)+'.besd','rb')as f:
        h=np.fromfile(f,'<i4',16);num=int(np.fromfile(f,'<u8',1)[0]);col=np.fromfile(f,'<u8',2*len(pr)+1).astype('int64');a=f.tell();begin=a+num*4
        for i,row in pr.iterrows():
            lo,mid,hi=col[2*i:2*i+3];n=mid-lo;f.seek(a+4*lo);ids=np.fromfile(f,'<u4',n)
            f.seek(begin+4*lo);val=np.fromfile(f,'<f4',2*n)
            yield row[1],pd.DataFrame({'row':ids,'qb':val[:n],'qs':val[n:]})
def main():
    mapping=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t').set_index('ensembl').gene.to_dict()
    epi=pd.read_csv(W/'probes.tsv',sep='\t');epi=epi[epi.tissue=='eQTLGen'].set_index('probe')
    g=pd.read_csv(W/'regional_GWAS.tsv.gz',sep='\t');g=g[g.af_alt.between(.01,.99)&(g.se>0)&(g.ref.str.len()==1)&(g.alt.str.len()==1)&~(g.ref+g.alt).isin(['AT','TA','CG','GC'])];gd={c:v for c,v in g.groupby('chr')}
    h=pd.read_csv(W/'eQTLGen/harmonized.tsv.gz',sep='\t').set_index('row')
    esi=pd.read_csv(W/'eQTLGen/qtl.esi',sep=r'\s+',header=None,names=EC)
    rows=[]
    for probe,q in iterbesd(W/'eQTLGen/qtl'):
        p=epi.loc[probe];sym=mapping.get(probe.split('.')[0],probe)
        eq=q.join(esi[['bp37','a1','a2','eqtl_af']],on='row');eq=eq[(abs(eq.bp37-p.bp37)<=1000000)&eq.eqtl_af.between(.01,.99)&(eq.a1.str.len()==1)&(eq.a2.str.len()==1)&~(eq.a1+eq.a2).isin(['AT','TA','CG','GC'])].copy()
        assert len(eq)>0.40*len(q),(sym,len(eq),len(q))
        full=gd[p.chr];full=full[(abs(full.bp38-p.bp38)<=1000000)];z=h.join(eq.set_index('row')[['qb','qs']],how='inner').copy();z=z[abs(z.bp38-p.bp38)<=1000000];z['qb']*=z.orientation
        rows.append(analyze(sym,'eQTLGen blood',z,full,eq))
    put('Blood regional coloc',pd.DataFrame(rows));print(len(rows),'probes',flush=True)
if __name__=='__main__':main()

