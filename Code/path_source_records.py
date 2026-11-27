"""Record public source releases and the cohort eligibility ledger."""
from pathway_inputs import W,SRC,ROOT,put
import pandas as pd,hashlib,shutil
def run():
    dest=SRC/'Definitions';dest.mkdir(exist_ok=True)
    for f in [W/'msig.txt',*W.glob('*.grp'),W/'kegg_kera.data',W/'GAG.sets',W/'FinnGen receipt.json',W/'fibroatlas_figshare.json',W/'ftpmap.txt']:
        if f.exists():shutil.copy2(f,dest/f.name)
    rows=[]
    def rec(name,url,ver,scope,file=None):
        sig=hashlib.file_digest(file.open('rb'),'sha256').hexdigest() if file else ''
        rows.append([name,url,ver,scope,sig])
    rec('R13 disc GWAS','https://storage.googleapis.com/finngen-public-data-r13/summary_stats/finngen_R13_M13_INTERVERTEB.gz','FinnGen R13, GRCh38','53,270 cases and 347,768 controls. GCS MD5 7c44656bc506f3908b8ecb00762eacc4.')
    rec('GAG definition','https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/REACTOME_GLYCOSAMINOGLYCAN_METABOLISM.html','MSigDB retrieved 2026-11-27','Human Reactome root and the retrieved branch lists.',W/'msig.txt')
    rec('Core proteoglycans','https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/NABA_PROTEOGLYCANS.html','MSigDB retrieved 2026-11-27','Human matrisome collection.',W/'NABA_PROTEOGLYCANS.grp')
    rec('Keratan sulfate','https://rest.kegg.jp/link/hsa/hsa00533','KEGG retrieved 2026-11-27','Human pathway membership including FUT8.',W/'kegg_kera.data')
    rec('HGNC','https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt','HGNC retrieved 2026-11-27','Approved symbols, Ensembl and Entrez IDs.',W/'genes.tsv')
    rec('MAGMA','https://cncr.nl/research/magma/','Linux author distribution','SNP-wise gene test and competitive set regression.',W/'magma')
    rec('Gene coordinates','https://cncr.nl/research/magma/','NCBI37.3','Protein-coding genes with 10 kb on either side.',W/'NCBI37.3.gene.loc')
    rec('Joint windows','https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/wgEncodeGencodeCompV29.txt.gz','GENCODE v29','Autosomal gene TSS range plus 1 Mb.',W/'gencode29.gz')
    rec('Coordinate conversion','https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz','UCSC hg19 to hg38','Unique same-chromosome lift and allele verification.',W/'chain.data')
    rec('SMR','https://yanglab.westlake.edu.cn/software/smr/download.html','1.3.1, Windows x86_64','Native cis-SMR and HEIDI.')
    rec('LD reference','https://www.internationalgenome.org/category/phase-3/','1000 Genomes Phase 3','Finnish n=99 and European n=503.',W/'samples.data')
    rec('Blood QTL','https://www.eqtlgen.org/cis-eqtls.html','eQTLGen phase I 20191212','Full blood cis summary associations, up to 31,684 participants.')
    rec('GTEx lite','https://yanglab.westlake.edu.cn/software/smr/#DataResource','GTEx v8 lite','Four available contexts, instrument analyses only.')
    for code,t in [('QTD000519','Synovium, n=72'),('QTD000524','Low-grade cartilage, n=69'),('QTD000529','High-grade cartilage, n=69')]:
        rec(code,'https://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000028/'+code+'/'+code+'.all.tsv.gz','eQTL Catalogue R7, Steinberg_2020',t+'. Full nominal cis results. Checksum refers to the source tabix index.',ROOT.parent/(code+'.all.tsv.gz.tbi'))
    rec('Four-country IDD','https://doi.org/10.1038/s41467-022-28167-1','981,812 individuals','Public-data-derived gene weights as overlapping-GWAS sensitivity.',SRC/'MAGMA deCODE.tsv.gz')
    rec('scDRS','https://doi.org/10.1038/s41588-022-01167-z','scDRS 1.0.2','Native score_cell, donor-balanced contrast, 1,000 matched controls.')
    for co in ['GSE153066','GSE165722','GSE244889','GSE230809','GSE251686']:
        rec(co,'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc='+co,'GEO count matrices','Human NP raw counts.')
    rec('Annotated atlas','https://doi.org/10.6084/m9.figshare.26019766.v1','Disc.rds v1, CC BY 4.0','File 47006623, verified MD5 bff4673eb36bfa48005dbcbba0c36ab2. RNA counts and published labels.')
    rec('FinnGen phenome','https://r13.finngen.fi/','FinnGen R13 PheWeb','135 unique index variants. Numerical responses only for nominal P < 0.05; all slots retained.')
    rec('UK Biobank phenome','https://pheweb.org/UKB-SAIGE/','UKB SAIGE PheWeb, GRCh37','135 allele- and rsID-confirmed variants, 1,403 endpoint family.')
    put('Public pathway resources',pd.DataFrame(rows,columns=['resource','official_source','version','scope','sha256_where_available']))
    design=[('GSE230809','NP',11,'Anatomically separated NP; AF excluded.'),('GSE244889','NP',6,'Adult eligibility; 17-year specimen excluded.'),('GSE251686','NP',5,'NP3 excluded; embedded NUL bytes in the deposited numeric stream were also present in fresh GEO response.'),('GSE153066','NP',14,'Eligible donor roster from primary tables.'),('GSE165722','NP',6,'Frozen eligible subjects. Tu cell-annotation crosswalk uses exact cell and sample keys.'),('CNP0002664','NP',4,'NP4 and NP8 share patient key Donor3 with conflicting ages in the public annotation. Both excluded here.'),('PRJCA014236','Mixed disc',11,'Adult mixed NP/AF; sensitivity only.'),('GSE70362','Bulk NP',0,'No individual cells.'),('GSE160756','Public atlas subset',0,'Two adult units present in the deposited object, below test minimum.')]
    put('Cohort selection',pd.DataFrame(design,columns=['series','tissue','included_units','basis']))
if __name__=='__main__':run()

