"""Native scDRS 1.0.2 scores, donor-balanced competitive tests and held-out marker checks."""
from pathlib import Path
import os,sys,json
import numpy as np,pandas as pd
from scipy import sparse
import anndata as ad,scdrs
from scipy.stats import wilcoxon
W=Path(os.environ.get('GAG_WORK','/mnt/h/GAG_work_20261127'));ROOT=Path(__file__).resolve().parents[1];SRC=ROOT/'Source/Pathway atlas'
def run(c):
    path=W/'cells'/c;d=pd.read_csv(path/'obs.tsv',sep='\t');genes=pd.read_csv(path/'genes.txt',header=None)[0].astype(str)
    x=sparse.load_npz(path/'X.npz').tocsr();assert len(d)==x.shape[0]
    trait=os.environ.get('GAG_SC_TRAIT','deCODE');prefix='R13 ' if trait=='R13' else '';mg=pd.read_csv(SRC/('MAGMA '+trait+'.tsv.gz'),sep='\t').drop_duplicates('symbol').set_index('symbol');pg=set(pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t').gene)
    excluded=set((path/'excluded_markers.txt').read_text().splitlines())
    original=d.library_size.to_numpy();keep=(x.getnnz(axis=0)>=max(10,int(.001*x.shape[0])))&genes.isin(mg.index).to_numpy()&~genes.isin(excluded).to_numpy()
    selected=genes[keep].tolist();x=x[:,keep].multiply(1e4/original[:,None]).tocsr().astype('float32');x.data=np.log1p(x.data)
    d.index=pd.Index([f'{a}|{b}'for a,b in zip(d.donor,d.barcode)]);assert d.index.is_unique
    a=ad.AnnData(X=x,obs=d,var=pd.DataFrame(index=selected))
    cov=pd.get_dummies(d.donor,drop_first=True,dtype=float);cov['log_umi']=np.log(original);cov['detected']=d.detected;cov=(cov-cov.mean())/cov.std()
    scdrs.pp.preprocess(a,cov=cov,n_chunk=15)
    stats=a.uns['SCDRS_PARAM']['GENE_STATS'];z=mg.ZSTAT.reindex(stats.index)
    # A coarsened GWAS-strength-matched null is in addition to scDRS's standard mean/variance null.
    b1=pd.qcut(stats['mean'].rank(method='first'),6,labels=False);b2=pd.qcut(stats['var'].rank(method='first'),5,labels=False);b3=pd.qcut(z.rank(method='first'),5,labels=False)
    stats['expr_var_gwas']=b1.astype(str)+'_'+b2.astype(str)+'_'+b3.astype(str)
    top=mg.loc[~mg.index.isin(excluded)].nlargest(1000,'ZSTAT').index.intersection(stats.index)
    focuses=mg.loc[mg.index.isin(pg-excluded)&(mg.ZSTAT>0)].index.intersection(stats.index)
    signatures={'IDD genome':(top,'mean_var'),'IDD without GAG':(top.difference(list(pg)),'mean_var'),'GAG matched':(focuses,'expr_var_gwas'),'GAG standard':(focuses,'mean_var')}
    if trait=='R13':
        nearby=set()
        for anchor in ['CHST3','FUT8']:
            cen=mg.loc[anchor];nearby.update(mg.index[(mg.CHR==cen.CHR)&(mg.STOP>=cen.START-1000000)&(mg.START<=cen.STOP+1000000)])
        signatures={'R13 genome':(top,'mean_var'),'R13 GAG matched':(focuses,'expr_var_gwas'),'R13 GAG omit loci':(focuses.difference(sorted(nearby)),'expr_var_gwas')}
    reported=[];units=[];members=[]
    for name,(ids,control) in signatures.items():
        assert len(ids)>=20,(c,name,len(ids))
        print(c,name,len(ids),flush=True)
        for g in ids:members.append([c,name,g,mg.at[g,'ZSTAT'],control])
        v=scdrs.method.score_cell(a,ids.tolist(),gene_weight=mg.loc[ids,'ZSTAT'].tolist(),ctrl_match_key=control,n_ctrl=1000,weight_opt='vs',random_seed=2701,return_ctrl_norm_score=True,verbose=False)
        control_cols=[k for k in v if k.startswith('ctrl_norm_score')];assert len(control_cols)==1000
        X=v[['norm_score',*control_cols]].to_numpy();assert np.isfinite(X).all()
        for key in ['state']+(['author_state'] if 'author_state' in d else []):
            state_col=d[key].fillna('Unassigned')
            for rawstate in sorted(set(state_col)-{'Unassigned'}):
                state=('Published '+rawstate) if key=='author_state' else rawstate
                diffs=[];absol=[]
                for donor,ix in d.groupby('donor').indices.items():
                    inside=ix[(state_col.iloc[ix]==rawstate).to_numpy()];outside=ix[((state_col.iloc[ix]!=rawstate)&(state_col.iloc[ix]!='Unassigned')).to_numpy()]
                    if len(inside)<15 or len(outside)<15:continue
                    own=X[inside].mean(axis=0);delta=own-X[outside].mean(axis=0);diffs.append(delta);absol.append(own)
                    units.append([c,name,state,donor,len(inside),len(outside),own[0],delta[0],float(np.median(delta[1:]))])
                if len(diffs)<3:
                    reported.append([c,name,state,len(diffs),np.nan,np.nan,np.nan,np.nan,np.nan,np.nan]);continue
                vdelta=np.mean(diffs,axis=0);vabs=np.mean(absol,axis=0)
                pv=(1+np.sum(vdelta[1:]>=vdelta[0]))/1001;pa=(1+np.sum(vabs[1:]>=vabs[0]))/1001
                obs=np.asarray(diffs)[:,0];cons=np.mean(obs>0)
                reported.append([c,name,state,len(obs),vdelta[0],pv,vabs[0],pa,cons,np.min([(obs.sum()-o)/(len(obs)-1)for o in obs])])
    res=pd.DataFrame(reported,columns=['cohort','signature','state','eligible_donors','contrast','mc_p','mean_score','absolute_mc_p','positive_donor_fraction','min_loo_mean'])
    res.to_csv(SRC/(prefix+c+' scDRS tests.tsv'),sep='\t',index=False)
    pd.DataFrame(units,columns=['cohort','signature','state','donor','cells','other_cells','score','contrast','matched_control_median']).to_csv(SRC/(prefix+c+' donor contrasts.tsv'),sep='\t',index=False)
    pd.DataFrame(members,columns=['cohort','signature','gene','MAGMA_Z','control']).to_csv(SRC/(prefix+c+' signature genes.tsv.gz'),sep='\t',index=False)
    held=[col for col in d if col.startswith('heldout_')];summary=d.groupby(['donor','state'])[held].mean().reset_index();summary['cohort']=c;summary.to_csv(SRC/(prefix+c+' heldout markers.tsv'),sep='\t',index=False)
    counts=d.groupby(['donor','state']).size().rename('cells').reset_index();counts['cohort']=c;counts.to_csv(SRC/(prefix+c+' state counts.tsv'),sep='\t',index=False)
if __name__=='__main__':
    for cohort in sys.argv[1:]:run(cohort)

