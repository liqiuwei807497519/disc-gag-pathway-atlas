"""Evidence layers for the pathway atlas. All plots use published gene, donor or endpoint units."""
from atlas_forms import *
from pathlib import Path
from matplotlib import colors
D=SRC/'Pathway atlas'
def read(n):return pd.read_csv(D/(n+'.tsv'),sep='\t')
def gz(n):return pd.read_csv(D/(n+'.tsv.gz'),sep='\t')
CO=['GSE230809','GSE153066','GSE165722','GSE244889','GSE251686','CNP0002664','PRJCA014236']
LAB=['G230809','G153066','G165722','G244889','G251686','C2664','P14236']
ST=['Matrix cartilage','Fibrotic matrix','Inflammatory stress','Hypertrophic','Cycling']
SHORT=['Cartilage','Fibrotic','Stress','Hypertrophic','Cycling']
TISS=['eQTLGen','Muscle_Skeletal','Nerve_Tibial','Cells_Cultured_fibroblasts','Whole_Blood','Synovium','Low-grade cartilage','High-grade cartilage']
TL=['Blood EQG','Muscle','Nerve','Fibroblasts','GTEx blood','Synovium','Low cart.','High cart.']
C4=['eQTLGen','Synovium','Low-grade cartilage','High-grade cartilage']
def probability_bar(f,x,y):norm_key(f,[x,y,.28,.018],0,1,SEA,None)
def main_genetics(p):
    v=read('Pathway gene association');v=v.sort_values(['module','R13_P','gene']).reset_index(drop=True)
    f=panel(p,'h',v,'FinnGen R13 MAGMA gene associations across the 169-member frozen family. Each point is an autosomal tested gene, grouped by pathway role. The dashed line is the 169-gene Bonferroni threshold. The three leading labels identify gene regions; nearby CHST3 and SPOCK2 share a locus.')
    a=layer(f,[.13,.26,.82,.58]);mask=v.R13_P.notna();xx=np.arange(len(v));yy=-np.log10(v.R13_P);a.scatter(xx[mask],yy[mask],c=np.where(v.loc[mask,'R13_Bonferroni169']<.05,RED,TEAL),s=8,lw=0)
    a.axhline(-np.log10(.05/len(v)),color=G,ls=':',lw=.6)
    for gene,offset in [('CHST3',(3,3)),('SPOCK2',(4,1)),('CHSY3',(2,3))]:
        i=v.index[v.gene==gene][0];a.annotate(gene,(i,yy[i]),xytext=offset,textcoords='offset points',ha='right'if offset[0]<0 else'left',fontsize=5.6,color=RED)
    a.set(xlim=(-5,len(v)+4),ylim=(-.3,16),xlabel='Genes grouped by pathway role',ylabel='−log₁₀ P');txt(f,.19,.89,'162 tested / 169 nominated',fontsize=5.8)
    whole=read('Tissue specific prioritization');z=whole[whole.gene.isin(['CHST3','FUT8','SPOCK2','ST3GAL6'])&whole.tissue.isin(C4)].copy()
    f=panel(p,'j',z,'Colocalization posterior for four prioritized candidates in the complete blood, synovial and cartilage data. A filled circle marks H4 ≥ 0.8 with at least 80% of both regional ABF masses retained. Grey marks an unevaluable comparison.')
    genes=['CHST3','FUT8','SPOCK2','ST3GAL6'];m=z.pivot(index='gene',columns='tissue',values='H4').reindex(index=genes,columns=C4)
    a=layer(f,[.28,.29,.65,.55]);im=cells(a,m,['Blood','Syn.','Low','High'],m.index,(0,1),SEA)
    for row in z[z.shared_signal].itertuples():a.scatter(C4.index(row.tissue),genes.index(row.gene),s=17,marker='o',c='white',ec=INK,lw=.4)
    scalebar(f,im,[.35,.105,.34,.023],[0,1],'H4')
    z=read('Phenome index summaries');v=z.groupby('resource').agg(indices=('key','size'),catalogue=('endpoint_rows','sum'),quantified=('quantified','sum'),eligible=('eligible','sum'),FW_hits=('familywise_hits','sum')).reset_index()
    f=panel(p,'l',v,'Phenome-wide tests at 135 distinct index variants. Dot area gives the number of familywise significant variant–endpoint pairs within each resource; printed counts give eligible quantitative tests and familywise hits. FinnGen unreturned statistics remain unavailable. UK Biobank uses its own full planned denominator.')
    a=layer(f,[.10,.19,.84,.57]);a.set_xlim(0,1);a.set_ylim(-.5,1.5);a.axis('off')
    for i,(nm,label)in enumerate([('FinnGen R13','FinnGen'),('UKB SAIGE','UKB')]):
        row=v[v.resource==nm].iloc[0];a.text(.01,1-i,label,fontsize=6,va='center');a.scatter(.49,1-i,s=5*row.FW_hits,c=[TEAL,BLUE][i],edgecolor='white',lw=.45);a.text(.69,1-i,f'{row.FW_hits:d}',weight='bold',fontsize=8,va='center');a.text(.01,.68-i,f'{row.eligible:,} tests',fontsize=5.6,color=G)
    txt(f,.12,.85,'Familywise hits',fontsize=6.1,weight='bold')
def cell_landscape(p):
    all_=read('Cell state tests');z=all_[(all_.signature=='R13 GAG matched')&all_.state.isin(ST)]
    donor=read('Donor state comparisons');donor=donor[(donor.signature=='R13 GAG matched')&donor.state.isin(ST)]
    f=panel(p,'d',donor,'FinnGen-weighted scDRS localization in matrix-lineage cells. The top field shows the mean within-donor contrast between each state and other assigned states in that source. A diamond marks family-adjusted q < 0.05. Six NP cohorts share one family and the mixed-tissue PRJCA series forms a separate sensitivity. Below, individual donor contrasts for cartilage-matrix and fibrotic-matrix programs are offset within each cohort. Gene-set controls match expression mean, variance and GWAS strength.')
    m=z.pivot(index='state',columns='cohort',values='contrast').reindex(index=ST,columns=CO);a=layer(f,[.18,.57,.75,.29]);im=cells(a,m,None,SHORT,(-1,1));a.axvline(5.5,c='white',lw=2)
    for x in z[z.q_group<.05].itertuples():a.scatter(CO.index(x.cohort),ST.index(x.state),s=17,marker='D',c='white',ec=INK,lw=.4)
    for j,g in enumerate(LAB):txt(f,.18+.75*(j+.5)/7,.88,g,ha='center',fontsize=5.7)
    txt(f,.18,.94,'NP cohorts',weight='bold',fontsize=6.3);txt(f,.812,.94,'Mixed IVD',color=G,fontsize=5.7)
    b=layer(f,[.18,.19,.75,.28]);b.axhline(0,c=G,lw=.6,ls=':')
    for j,g in enumerate(CO):
        for i,(st,col)in enumerate(zip(ST[:2],[TEAL,RED])):
            vv=donor[(donor.cohort==g)&(donor.state==st)].sort_values('donor').contrast.to_numpy()
            xp=j+(i-.5)*.36
            if len(vv):b.scatter(xp+np.linspace(-.065,.065,len(vv)),vv,c=col,s=9,lw=.23,ec='white');b.hlines(vv.mean(),xp-.14,xp+.14,color=INK,lw=1)
    b.set(xlim=(-.5,6.5),xticks=range(7),xticklabels=LAB,ylabel='Donor score Δ');b.tick_params(axis='x',labelsize=5.6);txt(f,.18,.488,'Cartilage matrix',color=TEAL,weight='bold');txt(f,.49,.488,'Fibrotic matrix',color=RED,weight='bold')
    norm_key(f,[.26,.085,.26,.015],-1,1,BAL,None);txt(f,.55,.074,'Within-source scDRS contrast',fontsize=5.7)
    z=all_[(all_.signature=='R13 GAG matched')&(all_.definition=='published')];states=['Published ChonNP','Published FibroNP','Published RegNP','Published ProgNP','Published CyclingNP'];co=['CNP0002664','GSE165722','PRJCA014236']
    f=panel(p,'h',z,'Independent labels from the published atlas applied to the same scored cells in three source series. The matched diamond indicates q < 0.05 within the published-label test family. Tu cells with an exact barcode match reuse the GSE165722 score; they do not create another cohort.')
    m=z.pivot(index='cohort',columns='state',values='contrast').reindex(index=co,columns=states);a=layer(f,[.15,.37,.64,.49]);im=cells(a,m,['ChonNP','FibroNP','RegNP','ProgNP','CyclingNP'],['C2664','G165722','P14236'],(-1,1))
    for row in z[z.q_group<.05].itertuples():a.scatter(states.index(row.state),co.index(row.cohort),marker='D',c='white',ec=INK,lw=.4,s=9)
    norm_key(f,[.825,.51,.12,.055],-1,1,BAL,None)
def turnover_link(p):
    z=read('Functional node expression');genes=['CHST3','FUT8','B3GAT3','B3GALT6','CHST11','CHSY3'];q=z[(z.gene.isin(genes))&(z.state.isin(ST[:2]))&(z.cohort!='PRJCA014236')]
    m=q.groupby(['cohort','state','gene']).difference.mean().groupby(['state','gene']).median().unstack().reindex(index=ST[:2],columns=genes)
    f=panel(p,'b',q,'RNA abundance in the two matrix programs for selected genetic and biochemical candidates. Colour is the median across the six NP series of their mean within-donor difference in log1p(CP10k). RNA is not converted to catalytic activity. The adjacent turnover analysis constrains product balances using measured tissue amounts.')
    a=layer(f,[.23,.32,.72,.44]);im=cells(a,m,genes,['Cartilage','Fibrotic'],(-.5,.5));plt.setp(a.get_xticklabels(),rotation=45,ha='right',rotation_mode='anchor')
    norm_key(f,[.34,.105,.35,.02],-.5,.5,BAL,None);txt(f,.19,.87,'Within-donor RNA contrast',fontsize=6)

