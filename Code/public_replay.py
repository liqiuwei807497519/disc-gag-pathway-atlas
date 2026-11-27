"""Recompute published turnover, association and state summaries from the public package."""
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile
import argparse,gzip
import numpy as np
import pandas as pd
from sulfation_turnover import trajectory
ROOT=Path(__file__).resolve().parents[1]
SOURCE=ROOT/'Source'
def table(folder,name):
    return pd.read_csv(SOURCE/folder/(name+'.tsv'),sep='\t')
def check_model():
    region=table('Edition','Regional kinetic inputs').set_index('level')
    select=table('Edition','Selectivity inputs').set_index('anchor').loss4_over_loss6
    expected=table('Age and turnover','Human turnover feasibility')
    assert len(expected)==len(region)*len(select) and not expected.duplicated(['anchor','level']).any()
    for r in expected.itertuples():
        z=region.loc[r.level];h=select.loc[r.anchor];p0=z.annular_6S_to_4S/(h+z.annular_6S_to_4S)
        j=(1-p0)*z.four_fold+p0*z.six_fold
        np.testing.assert_allclose([j,1/j,z.six_fold/z.four_fold],[r.required_relative_input_shared_rates,r.relative_common_loss_if_input_unchanged,r.ratio_fold],rtol=2e-9)
    ends=table('Age and turnover','Turnover steady states');curves=table('Age and turnover','Turnover trajectories')
    spec={'Unperturbed':(1,1,1,False),'Pool clamped':(.75,1,1,True),'Input unchanged':(.75,1,1,False),'Input and 4S capacity ×1.5':(.75,1.5,1.5,False)}
    fits=table('Edition','Linker capacity inputs')
    for enzyme,fit in fits.groupby('enzyme'):
        vel=(fit.apparent_Vmax*50/(fit.apparent_Km_uM+50)).set_axis(fit.state)
        spec[enzyme+'-limited input']=(.75,1,vel.unphosphorylated/vel.phosphorylated,False)
    count=0
    for name,(e6,e4,supply,clamp) in spec.items():
        for h in select:
            curve,result=trajectory(name,region.loc['L2/3','annular_6S_to_4S'],h,e6,e4,supply,clamp)
            ref=ends[(ends.scenario==name)&np.isclose(ends.loss4_over_loss6,h)]
            sample=curves[(curves.scenario==name)&np.isclose(curves.loss4_over_loss6,h)].sort_values('dimensionless_time_k4t')
            assert len(ref)==1 and len(curve)==len(sample)
            np.testing.assert_allclose(np.array(curve,dtype=object)[:,2:].astype(float),sample.iloc[:,2:].to_numpy(float),rtol=3e-8,atol=3e-10)
            np.testing.assert_allclose(np.array(result[6:],float),ref.iloc[0,6:].to_numpy(float),rtol=3e-8,atol=3e-10)
            count+=len(curve)
    assert count==len(curves) and len(ends)==len(select)*len(spec)
    print(f'{len(expected)} paired-level predictions; {len(ends)} steady states; {count} ODE time points.')
def check_genetics():
    x=table('Pathway atlas','SMR HEIDI full family').dropna(subset=['p_SMR'])
    np.testing.assert_allclose(x.b_SMR,x.b_GWAS/x.b_eQTL,rtol=.002,atol=3e-5)
    ref=table('Pathway atlas','External coloc replay')
    np.testing.assert_allclose(ref.official_R_H4,ref.reanalysis_H4,atol=1e-5)
    states=table('Pathway atlas','Cell state tests');q=states[(states.signature=='R13 GAG matched')&(states.state=='Matrix cartilage')&(states.scope=='NP cohort')]
    assert len(q)==6 and q.contrast.gt(0).all() and q.q_group.lt(.05).sum()==3
    print(f'{len(x)} evaluable SMR estimates across both LD panels; {len(ref)} R coloc comparisons; six NP cohort summaries.')
def check_phenome(path):
    with ZipFile(path) as archive:
        for name,field,expected in [('FinnGen phenome all.tsv.gz','test_eligible',53),('UK Biobank phenome.tsv.gz','eligible',5)]:
            with archive.open(name) as member,gzip.GzipFile(fileobj=member) as stream:
                x=pd.read_csv(stream,sep='\t',usecols=[field,'pval','family_slots','bonferroni'])
            z=x.loc[x[field]]
            corrected=np.minimum(1,z.pval*z.family_slots)
            np.testing.assert_allclose(corrected,z.bonferroni,atol=3e-9)
            assert (corrected<.05).sum()==expected
            print(f'{name}: {len(z)} eligible records; {expected} familywise hits.')
def render(output):
    from assemble_edition import new_panel
    import edition_panels,edition_extra
    from lxml import etree
    output.mkdir(exist_ok=True,parents=True)
    index=table('Edition','Publication panel index').set_index('tag')
    with TemporaryDirectory() as tmp:
        edition_panels.ED=edition_extra.ED=Path(tmp)
        for tag in ['3o','4o','9a','9c','9d','9e','9i','9j','9k','9m','9n','9o']:
            r=index.loc[tag]
            doc,svg,cap=new_panel(tag,(0,0,r.width_mm,r.height_mm))
            doc.save(output/(tag+'.pdf'));doc.close()
            etree.ElementTree(svg).write(str(output/(tag+'.svg')),encoding='UTF-8',xml_declaration=True)
    print('Twelve source-driven panels exported as vector PDF and SVG.')
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--phenome-zip',type=Path);parser.add_argument('--figures',type=Path);args=parser.parse_args()
    check_model();check_genetics()
    if args.phenome_zip:check_phenome(args.phenome_zip)
    if args.figures:render(args.figures)

