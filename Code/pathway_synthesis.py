"""Complete tested and untested families, matched-prior results and cell-state summaries."""
from pathway_inputs import *
from path_harmonize import TISSUES
from path_joint_regions import CODES
from path_phenome import bh
from scipy.stats import norm,rankdata
def genetics():
    panel=pd.read_csv(SRC/'Frozen pathway genes.tsv',sep='\t');allrows=[]
    names={**{t:t for t in TISSUES},**CODES}
    for t,lab in names.items():
        base=(W/t) if t in TISSUES else (W/'joint_SMR'/t)
        epi=pd.read_csv(base/'qtl.epi',sep=r'\s+',header=None,dtype=str);have=set(epi[1])
        for ref in ['FIN','EUR']:
            f=base/('result_'+ref+'.smr')
            if not f.is_file():raise FileNotFoundError(f)
            z=pd.read_csv(f,sep='\t').rename(columns={'probeID':'ensembl'});z.ensembl=z.ensembl.str.split('.').str[0];assert z.ensembl.is_unique
            joined=panel[['gene','ensembl','module']].merge(z,on='ensembl',how='left',validate='one_to_one');joined['tissue']=lab;joined['dataset']=t;joined['LD']=ref
            joined['status']=np.select([~joined.ensembl.isin(have),joined.p_SMR.isna(),joined.p_HEIDI.isna()],['no_source_probe','no_qualifying_shared_instrument','SMR_only_HEIDI_unavailable'],default='SMR_and_HEIDI')
            test=joined.dropna(subset=['p_SMR'])
            np.testing.assert_allclose(test.b_SMR,test.b_GWAS/test.b_eQTL,rtol=.002,atol=3e-5)
            calc=2*norm.sf(abs(test.b_SMR/test.se_SMR));assert np.max(abs(-np.log10(calc)+np.log10(test.p_SMR)))<.08
            allrows.append(joined)
    all_=pd.concat(allrows,ignore_index=True);primary=all_.LD=='FIN'
    for ref in ['FIN','EUR']:
        ok=all_.LD==ref;all_.loc[ok,'q_SMR_tested']=bh(all_.loc[ok,'p_SMR']);all_.loc[ok,'Bonferroni_planned']=np.minimum(1,all_.loc[ok,'p_SMR']*len(names)*len(panel))
    put('SMR HEIDI full family',all_);col=pd.concat([pd.read_csv(SRC/'Blood regional coloc.tsv',sep='\t'),*[pd.read_csv(SRC/(k+' joint coloc.tsv'),sep='\t')for k in CODES]],ignore_index=True)
    col['tissue']=col.tissue.replace({'eQTLGen blood':'eQTLGen'})
    z=panel[['gene','module']].merge(pd.DataFrame({'tissue':['eQTLGen',*CODES.values()]}),how='cross').merge(col,on=['gene','tissue'],how='left',validate='one_to_one')
    z['status']=z.status.fillna('no_eligible_region');put('Colocalization full family',z)
    index=all_[primary].merge(z.drop(columns='module'),on=['gene','tissue'],suffixes=('_SMR','_coloc'),how='left',validate='one_to_one')
    check=all_[~primary][['gene','tissue','p_HEIDI','nsnp_HEIDI','b_SMR','p_SMR']].rename(columns={k:k+'_EUR'for k in ['p_HEIDI','nsnp_HEIDI','b_SMR','p_SMR']})
    index=index.merge(check,on=['gene','tissue'],validate='one_to_one')
    index['SMR_FDR']=index.q_SMR_tested<.05;index['HEIDI_consistent']=(index.p_HEIDI>=.01)&(index.nsnp_HEIDI>=10)
    index['shared_signal']=(index.H4>=.8)&(index.status_coloc=='coverage_pass');index['sceptical_H4_pass']=index.H4_sceptical>=.8
    index['dual_support']=index.SMR_FDR&index.HEIDI_consistent&index.shared_signal
    index['EUR_HEIDI_concordant']=(index.p_HEIDI_EUR>=.01)&(index.nsnp_HEIDI_EUR>=10)&(np.sign(index.b_SMR)==np.sign(index.b_SMR_EUR))
    index['interpretation']=np.select([index.dual_support,index.shared_signal,index.SMR_FDR&(index.p_HEIDI<.01),index.SMR_FDR&index.HEIDI_consistent,index.SMR_FDR],['same-tissue primary convergence','shared regional signal','SMR with HEIDI heterogeneity','SMR with informative HEIDI','SMR without informative HEIDI'],default='no prioritized signal')
    put('Tissue specific prioritization',index)
    print(index[index.SMR_FDR|index.shared_signal][['gene','tissue','q_SMR_tested','p_HEIDI','p_HEIDI_EUR','H4','interpretation']].to_string(index=False),flush=True)
def state_summary():
    all_=pd.concat([pd.read_csv(f,sep='\t')for f in sorted(SRC.glob('* scDRS tests.tsv'))],ignore_index=True)
    for signature,sub in all_.groupby('signature'):
        test=sub.mc_p.notna();n=len(sub)
        if test.sum():all_.loc[sub.index[test],'q_group']=np.minimum(1,bh(sub.loc[test,'mc_p'])*n/test.sum())
    put('Cell state tests',all_)
    units=pd.concat([pd.read_csv(f,sep='\t')for f in sorted(SRC.glob('* donor contrasts.tsv'))],ignore_index=True);put('Donor state comparisons',units)
    h=pd.concat([pd.read_csv(f,sep='\t')for f in sorted(SRC.glob('* heldout markers.tsv'))],ignore_index=True)
    n=pd.concat([pd.read_csv(f,sep='\t')for f in sorted(SRC.glob('* state counts.tsv'))],ignore_index=True);h=h.merge(n,on=['cohort','donor','state'],validate='one_to_one');checks=[]
    for (co,dn),v in h[h.state!='Unassigned'].groupby(['cohort','donor']):
        for _,row in v.iterrows():
            other=v[v.state!=row.state]
            if row.cells<15 or other.cells.sum()<15:continue
            k='heldout_'+row.state;checks.append([co,dn,row.state,row[k]-np.average(other[k],weights=other.cells)])
    put('Marker specificity check',pd.DataFrame(checks,columns=['cohort','donor','state','independent_marker_delta']))
    print(all_[(all_.signature=='GAG matched')&(all_.q_group<.1)][['cohort','state','eligible_donors','contrast','mc_p','q_group']].to_string(index=False))
if __name__=='__main__':genetics();state_summary()

