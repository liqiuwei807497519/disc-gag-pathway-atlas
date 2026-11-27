"""Reader-facing source, method and sensitivity tables for the quantitative extension."""
from pathlib import Path
import pandas as pd,numpy as np
from openpyxl import Workbook
from public_sources import header,write_table
from age_bridge import OUT,ROOT
TABLES={
'Verified global age components':'Global age decomposition','Verified global age windows':'Global age windows',
'A1_population_and_prevalence_by_age':'Global query-derived inputs','A2_decomposition_cases':'Published decomposition',
'Donor age inputs':'Donor measurements','Cohort age associations':'Within-grade age associations','Regional age chemistry':'Stratified chemistry',
'Reference allele frequencies':'Panel allele frequencies','Phased reference haplotypes':'Phased haplotypes','Reference marker LD':'Phased LD','Reference genotype dosages':'Reference dosage counts','Genotype odds scenarios':'Genotype odds scenarios',
'MVP aligned stratum effects':'Aligned clinical effects','MVP transancestry meta':'MVP common-effect sensitivity',
'Purified linker capacities':'Linker input scenarios','Human turnover feasibility':'Regional flux bounds','Turnover trajectories':'Dynamic trajectories',
'Turnover steady states':'Steady states','Turnover parameter grid':'Allocation sensitivity','Conditional swelling grid':'Charge and water sensitivity','Human aggrecan turnover':'A1 residence benchmarks','Human NP charge benchmarks':'Human tracer charge benchmarks'}
def create():
    wb=Workbook(write_only=True);idx=wb.create_sheet('Contents');idx.freeze_panes='A2';idx.column_dimensions['A'].width=35;idx.column_dimensions['B'].width=64
    header(idx,['Worksheet','Source archive member','Rows'])
    for stem,name in TABLES.items():
        f=OUT/(stem+'.tsv');d=pd.read_csv(f,sep='\t')
        write_table(wb.create_sheet(name),d);idx.append([name,'Source/Age and turnover/'+f.name,len(d)])
    import json
    prov=json.loads((OUT/'Dataset provenance.json').read_text('utf8'));write_table(wb.create_sheet('Source provenance'),pd.DataFrame(prov))
    wb.save(ROOT/'Supplementary Data 4.xlsx')
if __name__=='__main__':create()

