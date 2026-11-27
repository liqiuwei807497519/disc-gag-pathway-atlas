"""Publish the complete eligible/unevaluable test families and compressed phenome outputs."""
from pathlib import Path
import json
from zipfile import ZipFile,ZIP_DEFLATED
from openpyxl import Workbook
import pandas as pd
from public_sources import write_table,header
ROOT=Path(__file__).resolve().parents[1];S=ROOT/'Source'/'Pathway atlas'
TABLES={'Frozen pathway genes':'Pathway definition','Pathway gene association':'MAGMA gene results','Competitive gene tests':'Competitive gene sets',
'SMR HEIDI full family':'SMR and HEIDI','Colocalization full family':'Regional coloc','Tissue specific prioritization':'Priority evidence',
'Instrument crosscheck':'Instrument checks','External coloc replay':'External R coloc checks','Regional reconstruction':'Focal posterior checks','LD reference sizes':'Reference LD panels',
'Scoring cohort denominator':'Cell denominators','Frozen state markers':'Marker definitions','Cell state tests':'scDRS state tests',
'Donor state comparisons':'Unit contrasts','Marker specificity check':'Heldout validation','Published label crosswalk':'Published annotations',
'Functional node expression':'Within-state RNA','Phenome index selection':'Index alleles','Phenome index summaries':'Phenome totals',
'Phenome download coverage':'FinnGen PheWeb coverage','UK Biobank coverage':'UKB PheWeb coverage','FinnGen significant phenotypes':'FinnGen significant',
'UKB significant phenotypes':'UKB significant','Public pathway resources':'Input versions','Cohort selection':'Cohort eligibility'}
def export():
    out=Workbook(write_only=True);idx=out.create_sheet('Contents');idx.column_dimensions['A'].width=36;idx.column_dimensions['B'].width=63;header(idx,['Worksheet','Source table','Rows'])
    for stem,title in TABLES.items():
        file=S/(stem+'.tsv');d=pd.read_csv(file,sep='\t');write_table(out.create_sheet(title),d);idx.append([title,file.name,len(d)])
    out.save(ROOT/'Supplementary Data 5.xlsx')
    with ZipFile(ROOT/'Supplementary Data 6.zip','w',ZIP_DEFLATED,compresslevel=2)as z:
        for f in ['FinnGen phenome all.tsv.gz','UK Biobank phenome.tsv.gz','Phenome index selection.tsv','Public pathway resources.tsv']:
            z.write(S/f,f)
if __name__=='__main__':export()

