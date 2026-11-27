"""Build the reader-facing source workbook with the same public keys as the SVG and PDF."""
from pathlib import Path
from openpyxl import Workbook
from openpyxl.cell import WriteOnlyCell
from openpyxl.styles import Font,PatternFill
from openpyxl.utils import get_column_letter
import pandas as pd
import json
from panel_sequence import letter_map
ROOT=Path(__file__).resolve().parents[1];S=ROOT/'Source';P=ROOT/'Proof'
SPECIAL={
'1a':['Atlas display tables/1a country rate register.tsv','NaturalEarth10m_v5.1.2.geojson'],'1d':['Population endpoints'],'1i':['Atlas display tables/1i ranked caseload spokes.tsv'],
'2c':['Atlas display tables/2c country contrast atlas.tsv','Atlas display tables/2c country order.tsv'],'2d':['Population endpoints'],
'3b':['MVP aligned loci'],'3c':['Disease locus','Synovium locus','FIN locus LD','Atlas display tables/3c pairwise Finnish LD.tsv','CHST3 annotation.json'],'3d':['Joint lead eQTL'],'3f':['Song allelic readouts'],'3g':['Song allelic readouts'],
'4a':['Atlas A'],'4b':['Marker dot values'],'4d':['Disc matrix donor profiles','Atlas display tables/4d within-series donor order.tsv'],'4e':['Donor verification','Rank correlation sensitivity'],'4f':['Workbook RNA donor inputs','Donor rank bands'],
'5a':['DIPPER six spatial entries','Workbook Human anatomical samples','Lumbar spine.svg'],'5b':['Atlas display tables/5b complete spatial background.tsv','Atlas display tables/5b focal matrix.tsv'],'5d':['Workbook Human anatomical samples','DIPPER six spatial entries','Workbook MRI sensitivity'],'5e':['Workbook ACAN peptide positions','Workbook Site annotations'],'5f':['Xu human NP CHST3 values'],'5g':['Joyce CHST3 specimens'],
'6a':['Aggrecan.svg'],'6b':['Gurr regional amounts'],'6c':['Gurr regional amounts'],'6e':['Human disc regional ratios'],'6f':['Gurr regional amounts'],
'7e':['Acceptor means','Acceptor fits'],'7f':['Acceptor means','Acceptor fits'],'7g':['Fibroblast CS chemistry'],
'8a':['Rat components'],'8b':['Rat screen','Atlas display tables/8b binned effect and limits.tsv'],'8d':['Verified rank of 5912 rat protein groups','Rat Reactome accession sets','Rat enrichment'],
'S1a':['Matched RNA differences'],'S1b':['Matched RNA differences'],'S1c':['Independent NP peptides'],'S1d':['Explant identification check'],'S1e':['Atlas display tables/S1e six-level reference field.tsv','Protein background contrasts'],'S1f':['Direct peptide level checks'],
'S2a':['Workbook RNA donor inputs','Donor rank bands'],'S2b':['Workbook RNA donor inputs','Donor rank bands'],'S2c':['Donor verification','Donor deletions','Atlas display tables/S2c omitted donor ranks.tsv'],'S2d':['Donor verification','Donor deletions'],
'S3b':['H7 acceptor means','H7 source values'],'S3c':['H7 denominator verification'],
'S4a':['CHO full matrix','Atlas display tables/S4a reference and class totals.tsv'],'S4b':['CHO full matrix'],'S4c':['CHO full matrix'],
'S5a':sorted(f.name for f in S.glob('HPA ENSG*.json')),'S5b':['Disc enzyme coverage'],'S5c':['DIPPER six spatial entries','Atlas display tables/S5c direct sequence field.tsv'],'S5d':['DIPPER six spatial entries'],
'S6b':['all_exact_CS_variant_gene_matches'],'S6d':['MPRA ledger','Atlas display tables/S6d reporter states.tsv'],
'S7a':['Human tissue coverage'],'S7b':['Disc enzyme observations'],'S7c':['Organelle references'],'S7d':['Paired gel cultures'],'S7e':['Direct peptide level checks','Atlas display tables/S7e peptide thresholds.tsv']}
def base_file(name):
    options=[S/name,S/(name+'.tsv.gz'),S/(name+'.tsv')]
    return next(x for x in options if x.is_file())
def files(n,k):
    tag=f'Figure {n}{k}.tsv';special=[base_file(v) for v in SPECIAL.get(f'{n}{k}',[])]
    drawn=S/'Redrawn panels'/tag
    if drawn.exists():
        add={'6k':['Liu regional scores'],'6m':['Liu regional loadings'],'3k':['Panel values/Figure 3k.tsv'],'8k':['Rat screen']}.get(f'{n}{k}',[])
        return [drawn]+[base_file(v) for v in add]
    if special:return special
    return [next(x for x in [S/part/tag for part in ['Panel data','Panel values','Population panel values']]if x.exists())]
def header(sheet,names):
    cells=[]
    for v in names:
        c=WriteOnlyCell(sheet,value=v);c.font=Font(name='Arial',bold=True,color='FFFFFF');c.fill=PatternFill('solid',fgColor='214A62');cells.append(c)
    sheet.append(cells)
def write_table(ws,df):
    ws.freeze_panes='B2'
    for j,col in enumerate(df.columns,1):ws.column_dimensions[get_column_letter(j)].width=min(35,max(12,len(str(col))+1))
    header(ws,df.columns)
    for row in df.itertuples(index=False,name=None):ws.append([None if pd.isna(x)else x for x in row])
    ws.auto_filter.ref='A1:'+get_column_letter(len(df.columns))+str(len(df)+1)
def build():
    book=Workbook(write_only=True);guide=book.create_sheet('Panel guide')
    guide.freeze_panes='C2'
    for c,w in zip('ABCDE',[12,10,56,21,96]):guide.column_dimensions[c].width=w
    header(guide,['Figure','Panel','Biological comparison or assay','Worksheet','Input files in editable archive'])
    registry=[];paired={'6j':'Family positional ratios','6k':'Fibroblast CS chemistry','6m':'Koike product comparisons','8k':'Paired gel cultures'}
    for n in [*map(str,range(1,10)),*['S'+str(i)for i in range(1,10)]]:
        audit=json.loads((P/f'Figure {n} layout.json').read_text('utf8'))
        for letter,entry in audit.items():
            k=entry['input_key'];src=files(n,k);ws=book.create_sheet('Figure '+n+letter)
            archive=[str(x.relative_to(ROOT)).replace('\\','/')for x in src]
            f=src[0]
            if '.tsv' in f.name:
                d=pd.read_csv(f,sep='\t')
                d.columns=['source_row' if str(x).startswith('Unnamed:')and 'source_row' not in d.columns else ('export_row' if str(x).startswith('Unnamed:')else x)for x in d.columns]
                if n=='5' and k=='a':d=d[d.gene.eq('CHST3')]
                if n=='8' and k=='a':d=d[d.eligible.eq(True)]
            elif n=='S5' and k=='a':
                records=[json.loads(x.read_text('utf8'))for x in src]
                d=pd.DataFrame([{'gene':row['gene_symbol'],'main_locations':', '.join(row['main_locations'] or []),'additional_locations':', '.join(row.get('additional_locations')or []),'source':a}for row,a in zip(records,archive)])
            else:d=pd.DataFrame({'source_file':archive,'description':'Source artwork for the chemical schematic. Additional vector elements are drawn by the supplied script.'})
            write_table(ws,d);guide.append([n,letter,entry['title'],ws.title,' | '.join(archive)])
            registry.append([n,letter,k,entry['title'],ws.title,' | '.join(archive)])
    # Retain the population endpoint master and the isotope/assay contexts cited in the text.
    for title,source in [('GBD 2023 global by age','Age and turnover/Verified global age components.tsv'),('Population endpoints','Population endpoints'),('Family urine and fibroblasts','Family positional ratios'),('Fibroblast biochemistry','Fibroblast CS chemistry'),('FAM20C product effects','Koike product comparisons')]:
        write_table(book.create_sheet(title),pd.read_csv(base_file(source),sep='\t'))
    guide.auto_filter.ref='A1:E239';assert len(registry)==238
    pd.DataFrame(registry,columns=['figure','published_letter','calculation_key','question','worksheet','archive_source']).to_csv(S/'Panel source key.tsv',sep='\t',index=False)
    book.save(ROOT/'Supplementary Data 3.xlsx')
if __name__=='__main__':build()

