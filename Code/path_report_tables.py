"""Generate complete evidence denominators, matched-cell family tests, and quantitative integration."""
from pathway_synthesis import genetics
from pathway_inputs import *
from path_phenome import bh
from scipy import sparse
from scipy.stats import norm
STATE=['Matrix cartilage','Fibrotic matrix','Inflammatory stress','Hypertrophic','Cycling']
PUB=['ChonNP','FibroNP','RegNP','ProgNP','CyclingNP']
COHORTS=['GSE230809','GSE244889','GSE251686','GSE153066','GSE165722','CNP0002664','PRJCA014236']
COHORT_LABEL={'GSE230809':'G230809','GSE244889':'G244889','GSE251686':'G251686','GSE153066':'G153066','GSE165722':'G165722','CNP0002664':'C2664','PRJCA014236':'P14236'}
def annotations():
    from path_cells_input import PROGRAMS,HOLD,POS,NEG
    rows=[]
    for name,genes in {**PROGRAMS,**{'holdout '+s:v for s,v in HOLD.items()},'matrix gate':' '.join(POS),'exclusion gate':' '.join(NEG)}.items():
        for gene in genes.split():rows.append([name,gene])
    put('Frozen state markers',pd.DataFrame(rows,columns=['purpose','gene']))
def gene_tests():
    p=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t');m=pd.read_csv(SRC/'MAGMA R13.tsv.gz',sep='\t');d=pd.read_csv(SRC/'MAGMA deCODE.tsv.gz',sep='\t')
    out=p.merge(m[['symbol','NSNPS','ZSTAT','P']].rename(columns={'symbol':'gene','P':'R13_P','ZSTAT':'R13_Z'}),on='gene',how='left').merge(d[['symbol','ZSTAT','P']].rename(columns={'symbol':'gene','ZSTAT':'deCODE_Z','P':'deCODE_P'}),on='gene',how='left')
    out['R13_Bonferroni169']=np.minimum(1,out.R13_P*len(p));out['deCODE_Bonferroni169']=np.minimum(1,out.deCODE_P*len(p));put('Pathway gene association',out)
    sets=pd.read_csv(W/'R13_GAG_sets.tsv',sep=r'\s+',comment='#');module=~sets.VARIABLE.isin(['GAG_union','GAG_union_minus_three_genes']);sets['module_q']=np.nan;sets.loc[module,'module_q']=bh(sets.loc[module,'P'])
    put('Competitive gene tests',sets)
def cells():
    scores=pd.concat([pd.read_csv(f,sep='\t')for f in sorted(SRC.glob('* scDRS tests.tsv'))],ignore_index=True);scores['definition']=np.where(scores.state.str.startswith('Published '),'published','marker-defined')
    scores['scope']=np.where(scores.cohort=='PRJCA014236','mixed IVD sensitivity','NP cohort')
    for (signature,definition,scope),d in scores.groupby(['signature','definition','scope']):
        cohorts=d.cohort.nunique();n=cohorts*5
        ok=d.mc_p.notna()
        if ok.any():
            scores.loc[d.index[ok],'q_group']=np.minimum(1,bh(d.loc[ok,'mc_p'])*n/ok.sum())
            scores.loc[d.index[ok],'q_absolute']=np.minimum(1,bh(d.loc[ok,'absolute_mc_p'])*n/ok.sum())
        scores.loc[d.index,'planned_family']=n
    assert not scores.duplicated(['cohort','signature','state']).any();put('Cell state tests',scores)
    donors=pd.concat([pd.read_csv(f,sep='\t')for f in sorted(SRC.glob('* donor contrasts.tsv'))],ignore_index=True);put('Donor state comparisons',donors)
    hel=[];count=[];expr=[];annot=[]
    genes=['CHST3','FUT8','SPOCK2','CHSY3','ST3GAL6','ACAN','B3GAT3','B3GALT6','CHST11','HYAL1','SLC13A1']
    for co in COHORTS:
        folder=W/'cells'/co;obs=pd.read_csv(folder/'obs.tsv',sep='\t');X=sparse.load_npz(folder/'X.npz');var=pd.Index(pd.read_csv(folder/'genes.txt',header=None)[0]);cnt=obs.groupby(['donor','state']).size();count.append([co,obs.donor.nunique(),len(obs),sum(obs.state!='Unassigned'),int('author_state' in obs)])
        if 'author_state'in obs:
            tab=obs.groupby(['donor','state','author_state']).size().rename('cells').reset_index();tab['cohort']=co;annot.extend(tab.to_dict('records'))
        for dn,idx in obs.groupby('donor').indices.items():
            for state in STATE:
                ix=idx[(obs.state.iloc[idx]==state).to_numpy()];other=idx[((obs.state.iloc[idx]!=state)&(obs.state.iloc[idx]!='Unassigned')).to_numpy()]
                if min(len(ix),len(other))<15:continue
                col='heldout_'+state;hel.append([co,dn,state,len(ix),len(other),obs[col].iloc[ix].mean()-obs[col].iloc[other].mean()])
                for g in genes:
                    if g not in var:continue
                    j=var.get_loc(g);x=X[ix,j].toarray().ravel();y=X[other,j].toarray().ravel();e=np.log1p(10000*x/obs.library_size.iloc[ix].to_numpy());b=np.log1p(10000*y/obs.library_size.iloc[other].to_numpy())
                    expr.append([co,dn,state,g,len(ix),len(other),np.mean(x>0),np.mean(y>0),e.mean(),b.mean(),e.mean()-b.mean()])
    put('Scoring cohort denominator',pd.DataFrame(count,columns=['cohort','sample_units','gated_cells','assigned_cells','author_crosswalk']));put('Marker specificity check',pd.DataFrame(hel,columns=['cohort','donor','state','inside','outside','independent_marker_delta']));put('Published label crosswalk',pd.DataFrame(annot))
    e=pd.DataFrame(expr,columns=['cohort','donor','state','gene','cells','other_cells','detected','other_detected','logCP10k','other_logCP10k','difference']);put('Functional node expression',e)
def phenome():
    sent=pd.read_csv(SRC/'Phenome index selection.tsv',sep='\t');fg=pd.read_csv(SRC/'FinnGen phenome all.tsv.gz',sep='\t');uk=pd.read_csv(SRC/'UK Biobank phenome.tsv.gz',sep='\t',dtype={'phenocode':str})
    r=[]
    for name,frame,key,eligible in [('FinnGen R13',fg,'key','test_eligible'),('UKB SAIGE',uk,'key38','eligible')]:
        for k,rows in frame.groupby(key):
            hits=rows[rows.bonferroni<.05].sort_values('pval');small=rows[rows[eligible]].sort_values('pval')
            r.append([name,k,'|'.join(sorted(set(sent.loc[sent.key==k,'gene']))),len(rows),rows.pval.notna().sum(),rows[eligible].sum(),len(hits),0 if hits.empty else hits.category.nunique(),None if small.empty else small.phenocode.iloc[0],None if small.empty else small.phenostring.iloc[0],np.nan if small.empty else small.pval.iloc[0]])
    put('Phenome index summaries',pd.DataFrame(r,columns=['resource','key','nominated_gene','endpoint_rows','quantified','eligible','familywise_hits','hit_categories','leading_code','leading_name','leading_P']))
    for nm,data in [('FinnGen',fg[fg.bonferroni<.05]),('UKB',uk[uk.bonferroni<.05])]:put(nm+' significant phenotypes',data)
if __name__=='__main__':
    genetics();annotations();gene_tests();cells();phenome()

