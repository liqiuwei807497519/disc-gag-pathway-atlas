"""Run the new analyses from the included tables. Use --fetch-phased to repeat the public VCF extraction."""
import argparse
import numpy as np,pandas as pd
import age_bridge,population_bridge,mvp_ancestry,sulfation_turnover
from age_bridge import OUT
def check_phase():
    h=pd.read_csv(OUT/'Phased reference haplotypes.tsv',sep='\t');a=pd.read_csv(OUT/'Reference allele frequencies.tsv',sep='\t').set_index(['reference_panel','rsid'])
    ld=pd.read_csv(OUT/'Reference marker LD.tsv',sep='\t')
    for name,g in h.groupby('reference_panel'):
        w=g.haplotype_count.to_numpy();total=w.sum();assert total==g.chromosomes.iloc[0]
        for row in ld[ld.reference_panel==name].itertuples():
            x=g[row.variant_1+'_'+row.allele_1].to_numpy();y=g[row.variant_2+'_'+row.allele_2].to_numpy()
            xx=np.average(x,weights=w);yy=np.average(y,weights=w);cov=np.average((x-xx)*(y-yy),weights=w);corr=cov/np.sqrt(xx*(1-xx)*yy*(1-yy))
            np.testing.assert_allclose(corr,row.signed_r,atol=1e-10)
        for token in ['rs4148932_C','rs4148941_A','rs1871452_A']:
            rs,allele=token.split('_');rr=a.loc[name,rs];expected=rr.frequency if rr.counted_allele==allele else 1-rr.frequency;np.testing.assert_allclose(np.average(g[token],weights=w),expected)
def main():
    args=argparse.ArgumentParser();args.add_argument('--fetch-phased',action='store_true');args.add_argument('--gbd-published-archive',default=None);o=args.parse_args()
    if o.gbd_published_archive:population_bridge.import_archive(o.gbd_published_archive)
    population_bridge.run();age_bridge.donors();age_bridge.allele()
    if o.fetch_phased:
        import reference_haplotypes;reference_haplotypes.run()
    check_phase();mvp_ancestry.run();sulfation_turnover.run()
    print('Verified global decomposition, donor tests, reference haplotypes, MVP synthesis, dynamics and charge balance.')
if __name__=='__main__':main()

