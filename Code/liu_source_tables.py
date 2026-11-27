"""Extract the deposited regional PCA tables from Liu et al., doi:10.22203/eCM.v035a09."""
import argparse
from pathlib import Path
from lxml import etree
import pandas as pd

def extract(xml):
    root=etree.parse(str(xml))
    doi=root.xpath('//article-meta/article-id[@pub-id-type="doi"]/text()')
    assert any(x.lower()=='10.22203/ecm.v035a09' for x in doi)
    for number,name,key,expected in [(4,'regional loadings','variable',15),(5,'regional scores','observation',28)]:
        label=f'Table {number}'
        rows=root.xpath('//table-wrap[label=$label]//tr',label=label)[1:]
        cells=[[' '.join(''.join(c.itertext()).split()) for c in row.xpath('th|td')]for row in rows]
        df=pd.DataFrame(cells,columns=[key,'PC1','PC2','PC3'])
        df[['PC1','PC2','PC3']]=df[['PC1','PC2','PC3']].astype(float)
        assert len(df)==expected and df[key].is_unique
        df['table']=label;df['doi']='10.22203/eCM.v035a09'
        yield 'Liu '+name,df
if __name__=='__main__':
    arg=argparse.ArgumentParser(description='Pass the published full-text JATS XML for PMC5865475.')
    arg.add_argument('xml',type=Path);arg.add_argument('--out',type=Path,default=Path(__file__).resolve().parents[1]/'Source')
    args=arg.parse_args()
    for name,df in extract(args.xml):df.to_csv(args.out/(name+'.tsv.gz'),sep='\t',index=False)

