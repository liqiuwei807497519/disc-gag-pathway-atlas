"""Global GBD 2023 age decomposition from public File S1, with six-order additive checks."""
import hashlib,itertools,io,zipfile
from pathlib import Path
import numpy as np,pandas as pd
from age_bridge import OUT,write
URL='https://mdpi-res.com/d_attachment/jcm/jcm-15-09193/article_deploy/jcm-15-09193-s001.zip'
def import_archive(path):
    with zipfile.ZipFile(path)as outer:
        with zipfile.ZipFile(io.BytesIO(outer.read('File S1. LBP_Minimal_Dataset.zip')))as inner:
            for key in ['A1_population_and_prevalence_by_age','A2_decomposition_cases','A3_age_profile']:
                d=pd.read_csv(io.BytesIO(inner.read('LBP_Minimal_Dataset/results/'+key+'.csv')))
                d[d.location=='Global'].to_csv(OUT/(key+'.tsv'),index=False,sep='\t')
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def run():
    a=pd.read_csv(OUT/'A1_population_and_prevalence_by_age.tsv',sep='\t');reported=pd.read_csv(OUT/'A2_decomposition_cases.tsv',sep='\t').set_index('sex')
    assert len(a)==120 and not a.duplicated(['year','sex','age']).any()
    a['start']=a.age.str.extract(r'(\d+)')[0].astype(int);a.loc[a.age.str.startswith('<'),'start']=0
    results=[]
    for sex,block in a.groupby('sex'):
        q=[block[block.year.eq(y)].sort_values('start').set_index('age')for y in [1990,2023]]
        assert q[0].index.equals(q[1].index)
        for b in q:np.testing.assert_allclose(b.Number,b['pop']*b.Rate/100000,atol=.01,rtol=2e-7)
        T=[b['pop'].sum()for b in q];w=[b['pop']/t for b,t in zip(q,T)];rates=[b.Rate/100000 for b in q]
        def cases(s):return T[s[0]]*w[s[1]]*rates[s[2]]
        terms=np.zeros((3,len(q[0])))
        for order in itertools.permutations(range(3)):
            state=[0,0,0]
            for idx in order:
                old=cases(state);state[idx]=1;terms[idx]+=(cases(state)-old).to_numpy()/6
        delta=q[1].Number-q[0].Number;np.testing.assert_allclose(terms.sum(axis=0),delta,atol=.1)
        for j,label in enumerate(['growth','aging','rates']):np.testing.assert_allclose(terms[j].sum(),reported.at[sex,label],rtol=1e-6,atol=3)
        for i,age in enumerate(q[0].index):
            results.append([sex,age,int(q[0].at[age,'start']),q[0].at[age,'Number'],q[1].at[age,'Number'],q[0].at[age,'Rate'],q[1].at[age,'Rate'],*terms[:,i],delta.iat[i]])
    dat=pd.DataFrame(results,columns=['sex','age','age_start','cases1990','cases2023','rate1990','rate2023','growth','aging','rates','net_change'])
    write('Verified global age components',dat)
    dat['window']=np.select([dat.age_start<50,dat.age_start<90],['<50','50–89'],default='90+')
    g=dat.groupby(['sex','window'],sort=False)[['cases1990','cases2023','growth','aging','rates','net_change']].sum().reset_index()
    for key in ['cases1990','cases2023','net_change']:g[key+'_share']=g[key]/g.groupby('sex')[key].transform('sum')
    write('Verified global age windows',g)
if __name__=='__main__':run()

