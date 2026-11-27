"""Release-wide variant PheWAS from the public FinnGen R13 PheWeb and prespecified UK Biobank checks."""
from pathway_inputs import *
from path_harmonize import TISSUES
from concurrent.futures import ThreadPoolExecutor,as_completed
from scipy.stats import norm
import requests,time
def bh(values):
    x=np.asarray(values,float);result=np.full(len(x),np.nan);ord_=np.flatnonzero(np.isfinite(x));ord_=ord_[np.argsort(x[ord_])]
    if len(ord_):result[ord_]=np.minimum(1,np.minimum.accumulate((x[ord_]*len(ord_)/np.arange(1,len(ord_)+1))[::-1])[::-1])
    return result
def leads():
    m=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t');lookup=m.dropna(subset='ensembl').set_index('ensembl').gene
    rows=[]
    for k in TISSUES:
        r=pd.read_csv(W/k/'result_FIN.smr',sep='\t');h=pd.read_csv(W/k/'harmonized.tsv.gz',sep='\t').set_index('rs')
        for v in r.itertuples():
            gene=lookup.get(v.probeID.split('.')[0],v.Gene);a=h.loc[v.topSNP]
            rows.append([gene,k,v.topSNP,int(a.chr),int(a.bp38),a.ref,a.alt,int(a.bp37),v.p_eQTL,a.chain_strand])
    s=pd.DataFrame(rows,columns=['gene','source','rsid','chr','bp38','ref','alt','bp37','p_instrument','chain_strand']).drop_duplicates('gene',keep='first')
    anchors=[['CHST3','disease anchor','rs4148932',10,72000036,'T','C',73759794,np.nan,'+'],['CHST3','NP allele','rs4148941',10,72009234,'C','A',73768992,np.nan,'+'],['CHST3','clinical marker','rs1871452',10,72012903,'T','A',73772661,np.nan,'+']]
    s=pd.concat([s,pd.DataFrame(anchors,columns=s.columns)],ignore_index=True);s['key']=s.apply(lambda v:f'{v.chr}-{v.bp38}-{v.ref}-{v.alt}',axis=1);put('Phenome index selection',s);return s
def retrieve(item):
    key,domain=item;cache=W/'phe_cache';cache.mkdir(exist_ok=True);fn=cache/(domain+'_'+key+'.json.gz')
    if fn.exists():return json.loads(gzip.decompress(fn.read_bytes()))
    url=('https://r13.finngen.fi/api/variant/' if domain=='FinnGen' else 'https://pheweb.org/UKB-SAIGE/api/variant/')+key
    for ix in range(3):
        try:
            r=requests.get(url,timeout=(7,30));r.raise_for_status();j=r.json()
            if domain=='FinnGen':
                chrom,pos,ref,alt=key.split('-');v=j['variant'];assert v['ref']==ref and v['alt']==alt and int(v['pos'])==int(pos)
            else:
                chrom,pos,ref,alt=key.split('-');assert j['ref']==ref and j['alt']==alt and int(j['pos'])==int(pos)
            assert len(j['results' if domain=='FinnGen'else'phenos'])>100
            fn.write_bytes(gzip.compress(r.content,compresslevel=3));return j
        except (requests.RequestException,KeyError,ValueError,AssertionError)as e:
            if ix==2:return {'error':str(e)[:200]}
            time.sleep(1+ix)
def run():
    sent=leads();keys=sent.key.unique();blocks=[];status=[]
    with ThreadPoolExecutor(6)as ex:
        jobs={ex.submit(retrieve,(k,'FinnGen')):k for k in keys}
        for job in as_completed(jobs):
            k=jobs[job];j=job.result()
            if 'error' in j:status.append([k,0,j['error']]);continue
            d=pd.DataFrame(j['results']);d=d[['phenocode','phenostring','category','beta','sebeta','pval','n_case','n_control']].copy();d.insert(0,'key',k);d['pval']=pd.to_numeric(d.pval,errors='coerce')
            assert not d.phenocode.duplicated().any();blocks.append(d);status.append([k,len(d),'downloaded'])
    d=pd.concat(blocks,ignore_index=True);d['pval']=pd.to_numeric(d.pval,errors='coerce');d['beta']=pd.to_numeric(d.beta,errors='coerce')
    d['test_eligible']=d.pval.between(0,1)&d.beta.notna()&(d.n_case>=100)
    ok=d.test_eligible;d['q_across_scan']=np.nan;d.loc[ok,'q_across_scan']=bh(d.loc[ok,'pval'])
    # Correct across every intended index and all public release endpoints, including unreturned tests.
    meta=json.loads((W/'pheninfo.txt').read_bytes());den=len(meta) if isinstance(meta,list) else len(meta.get('data',meta.get('phenos',[])))
    den=max(den,d.phenocode.nunique(),max(z[1]for z in status))
    d['family_slots']=len(keys)*den;d.loc[ok,'q_across_scan']=np.minimum(1,d.loc[ok,'q_across_scan']*len(keys)*den/ok.sum());d['effect_scale']=np.where(d.category.str.contains('quantitative',case=False,na=False),'source quantitative trait scale','log odds');d['bonferroni']=np.where(ok,np.minimum(1,d.pval*len(keys)*den),np.nan)
    d.to_csv(SRC/'FinnGen phenome all.tsv.gz',sep='\t',index=False);put('Phenome download coverage',pd.DataFrame(status,columns=['key','returned','status']))
    put('Phenome familywise hits',d[d.bonferroni<.05]);print('PheWAS',len(keys),den,len(d),sum(ok),sum(d.bonferroni<.05),flush=True)
    front=sent.drop_duplicates('key').copy();comp=str.maketrans('ACGT','TGCA')
    front['key37']=[f'{ch}-{bp}-{ref if strand=="+" else ref.translate(comp)}-{alt if strand=="+" else alt.translate(comp)}' for ch,bp,ref,alt,strand in zip(front.chr,front.bp37,front.ref,front.alt,front.chain_strand)]
    results=[];ustatus=[]
    with ThreadPoolExecutor(5) as ex:
        jobs={ex.submit(retrieve,(r.key37,'UKB')):r for r in front.itertuples()}
        for job in as_completed(jobs):
            r=jobs[job];j=job.result()
            if 'error' in j or r.rsid not in str(j.get('rsids','')).replace(',',' ').replace(';',' ').split():
                ustatus.append([r.key,r.key37,0,j.get('error','rsID mismatch')]);continue
            q=pd.DataFrame(j['phenos'])[['phenocode','phenostring','category','beta','sebeta','pval','num_cases','num_controls']].copy();q.insert(0,'key38',r.key);q.insert(1,'key37',r.key37);results.append(q);ustatus.append([r.key,r.key37,len(q),'downloaded'])
    put('UK Biobank coverage',pd.DataFrame(ustatus,columns=['key38','key37','returned','status']))
    if results:
        uk=pd.concat(results,ignore_index=True);ok=(uk.num_cases>=100)&uk.pval.between(0,1)&uk.beta.notna();uk['eligible']=ok;uk['family_slots']=len(front)*max(t.phenocode.nunique()for t in results);uk['bonferroni']=np.where(ok,np.minimum(1,uk.pval*uk.family_slots),np.nan);uk.to_csv(SRC/'UK Biobank phenome.tsv.gz',sep='\t',index=False);print('UKB',len(results),len(uk),sum(ok),flush=True)
if __name__=='__main__':run()

