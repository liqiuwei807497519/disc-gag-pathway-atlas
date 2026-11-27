from design import *
place('S1',[row(0,48,('a',.5),('b',.5)),row(48,51,('c',.55),('d',.45)),row(99,49,('e',.47),('f',.53))])
place('S2',[row(0,51,('a',.5),('b',.5)),row(51,52,('c',.5),('d',.5))])
place('S3',[row(0,55,('a',1)),row(55,50,('b',.53),('c',.47))])
place('S4',[row(0,97,('a',1)),row(97,47,('b',.54),('c',.46))])
place('S5',[row(0,55,('a',.60),('b',.40)),row(55,47,('c',1)),row(102,43,('d',1))])
place('S6',[chunk(0,0,73,96,('a',1)),chunk(73,0,107,52,('b',1)),chunk(73,52,107,44,('c',.48),('d',.52))])
place('S7',[row(0,51,('a',.51),('b',.49)),row(51,50,('c',.48),('d',.52)),row(101,40,('e',1))])
NAMES.update({'S1':['CHST3 versus linker coupling to ACAN','CHST3 versus linker coupling to COL2A1','Peptides in independent NP specimens','Donor-matched explant peptides','CHST3 against the protein background','Sensitivity to peptide support'],
'S2':['Donor ranks in GSE153066','Donor ranks in GSE70362','Donor influence on the ACAN association','Donor influence on the COL2A1 association'],
'S3':['Assay-specific recovery in H7 constructs','Y182C activity and products','GlcAT-I complementation'],
'S4':['Genotype effects relative to analyte-specific wild type','Products without a WT denominator','Linker loss and chain class'],
'S5':['Cellular compartments of focal proteins','Protein coverage by compartment','Focal proteins across anatomical sites','Sequence support in six central specimens'],
'S6':['Posterior mass across nominated genes','Exact variant–gene matches','Contact and model overlap','Reporter measurement and activity'],
'S7':['Clinical protein coverage','Central NP sulfotransferases','Organelle reference distributions','Paired gel and plastic cultures','Level-specific direct CHST3 peptides']})


install(SPECS,["S"+str(i) for i in range(1,8)])

from expansion_layout import add_supp
add_supp(SPECS,NAMES)

SPECS['S8']=(248,dict(a=(0,0,62,53),b=(62,0,118,53),c=(0,53,52,50),d=(52,53,68,50),e=(120,53,60,50),f=(0,103,66,53),g=(66,103,114,53),h=(0,156,62,46),i=(62,156,62,46),j=(124,156,56,46),k=(0,202,90,46),l=(90,202,90,46)))
NAMES['S8']=['Donor age and severity','Age conditional on severity','Three-marker linkage disequilibrium','MVP stratum effects','Regional age contrasts','Linker acceptor capacity','A condition for amount–ratio divergence','Ratio relaxation','Labelled pool survival','Human A1 residence time','Conditional osmotic pressure','Conditional hydration sensitivity']

SPECS['S9']=(245,dict(a=(0,0,114,60),b=(114,0,66,30),c=(114,30,66,30),d=(0,60,90,52),e=(90,60,90,52),f=(0,112,62,42),g=(62,112,64,42),h=(126,112,54,42),i=(0,154,82,49),j=(82,154,50,49),k=(132,154,48,49),l=(0,203,58,42),m=(58,203,56,42),n=(114,203,66,42)))
NAMES['S9']=['Variant-instrument coverage','Competitive pathway enrichment','HEIDI LD sensitivity','Blood FUT8 regional statistics','Synovial CHST3 regional statistics','Shared-prior sensitivity','FinnGen phenome-wide signals','UK Biobank phenome-wide signals','Disease score specificity','Omitted genetic loci','Held-out state markers','Donor concordance under published labels','Cohort sampling units','RNA expression of turnover-related candidates']
