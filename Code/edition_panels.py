"""Data-backed panels added to the November disc matrix edition; losses and supply are conditional."""
from pathlib import Path
import json,re
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.colors import ListedColormap
from studio import ROOT,SRC,style,INK
ED=SRC/'Edition'
TEAL='#0D7A7A'; PINK='#BE185D'; BLUE='#1D4ED8'; GREY='#758B9A'; LIGHT='#D6E1E7'
def read(name):
    for suffix in ('','.tsv','.tsv.gz'):
        f=SRC/(name+suffix)
        if f.is_file():return pd.read_csv(f,sep='\t')
    raise FileNotFoundError(name)
def write(name,d):
    d.to_csv(ED/(name+'.tsv'),sep='\t',index=False)
    return d
def step(a,x,y,labels,colors=None):
    a.plot(x,y,color=GREY,lw=.65,zorder=0);a.scatter(x,y,c=colors or TEAL,s=19,zorder=2)
    a.set_xticks(x,labels)
def make(tag,f):
    age='Age and turnover/'; pa='Pathway atlas/'
    a=f.add_axes([.16,.28,.78,.57]); cap=''; data=None
    if tag in ('8k','9j','9k'):
        from compact_response import binding_sets,charge
        a.remove();data,cap=binding_sets(f) if tag=='8k' else charge(tag,f)
        return write(tag,data),cap
    if tag in {'5o','7o','8o','9o','9p'}:
        from compact_spatial import clinical
        from compact_states import genotype,ligands
        from compact_turnover import phase,mechanism
        a.remove()
        if tag=='5o':
            data=clinical(f)
            cap='All pairwise within-study specimen contrasts are shown on separate colour scales. In the Xu NP cell series, each cell gives the log2 intensity ratio for one herniated sample against one trauma sample. In the Joyce intact NP series, each cell gives one degenerated minus healthy standardized abundance. The right-hand values summarize the original group comparisons. Pairs sharing a specimen are dependent.'
        else:
            data,cap={'7o':genotype,'8o':ligands,'9o':phase,'9p':mechanism}[tag](f)
        return write(tag,data),cap
    if tag=='1o':
        d=read('Edition/GBD 2023 YLD Table 2').iloc[:5]
        vals=d.iloc[:,4].str.replace('·','.').str.extract(r'([\d.]+) \(([\d.]+) to ([\d.]+)\)').astype(float)
        labs=['Low back pain','Depressive disorders','Anxiety disorders','Falls','Hearing loss']
        data=pd.DataFrame(dict(cause=d.iloc[:,0],mean=vals[0],lower=vals[1],upper=vals[2]))
        for i,(_,r) in enumerate(data.iterrows()):
            col=PINK if i==0 else GREY
            a.hlines(4-i,r.lower,r.upper,color=col,lw=1.4);a.scatter(r['mean'],4-i,s=22,c=col);a.text(r.upper+1,4-i,f'{r["mean"]:.1f}',va='center',fontsize=6)
        a.set(yticks=range(5),yticklabels=labs[::-1],xlabel='Global YLDs in 2023 (millions; 95% UI)',xlim=(0,105))
        cap='Five leading level-3 causes of years lived with disability, both sexes and all ages. Lines show 95% uncertainty intervals from the GBD 2023 Collaborators, Table 2.'
    elif tag=='2o':
        d=read('Population endpoints').query("sex=='Both' and table_kind=='country' and metric=='Prevalence'").copy()
        x=d.n_relative_change_pct;y=d.r_relative_change_pct
        data=d[['location','n_relative_change_pct','r_relative_change_pct']]; pos=(x>0)&(y<0)
        a.axhline(0,c=GREY,lw=.6);a.axvline(0,c=GREY,lw=.6);a.scatter(x,y,c=np.where(pos,TEAL,LIGHT),s=8,alpha=.8)
        a.set(xlabel='Case-count change (%)',ylabel='Standardized rate Δ (%)')
        a.set_position([.10,.29,.52,.56])
        groups=[(sum((x>0)&(y<0)),'Cases ↑   rate ↓'),(sum((x>0)&(y>0)),'Cases ↑   rate ↑'),(sum((x<0)&(y<0)),'Cases ↓   rate ↓')]
        b=f.add_axes([.78,.30,.16,.53]);b.barh(range(3),[g[0] for g in groups],color=[TEAL,PINK,GREY]);b.set(yticks=range(3),yticklabels=[g[1] for g in groups],xticks=[],xlim=(0,195));b.invert_yaxis()
        for ii,(ct,_) in enumerate(groups):b.text(ct+2,ii,str(ct),va='center',fontsize=6.2)
        cap='Each point represents one country or territory between 1990 and 2023. Teal marks increasing caseloads with decreasing age-standardized prevalence.'
    elif tag=='3o':
        d=read(pa+'Tissue specific prioritization')
        reg=read(pa+'Colocalization full family')
        records=[('SMR / HEIDI','Planned',len(d)),('SMR / HEIDI','SMR',d.p_SMR.notna().sum()),('SMR / HEIDI','HEIDI ≥10',d.nsnp_HEIDI.ge(10).sum()),('Coloc','Planned',len(reg)),('Coloc','H4 available',reg.H4.notna().sum()),('Coloc','Mass ≥80%',((reg.GWAS_ABF_fraction>=.8)&(reg.QTL_ABF_fraction>=.8)&reg.H4.notna()).sum()),('Coloc','High H4',((reg.H4>=.8)&(reg.GWAS_ABF_fraction>=.8)&(reg.QTL_ABF_fraction>=.8)).sum()),('Both','Same tissue',d.dual_support.sum())]
        data=pd.DataFrame(records,columns=['family','stage','n'])
        a.set_position([.09,.32,.72,.48]);xp=np.array([0,1,2,4,5,6,7,9]);a.bar(xp,np.log10(data.n+1),color=[GREY,TEAL,TEAL,GREY,BLUE,BLUE,PINK,INK])
        a.set_xticks(xp,data.stage,fontsize=5.6);a.set(ylabel='log₁₀ (n + 1)',ylim=(0,3.8))
        for i,r in enumerate(data.itertuples()):a.text(xp[i],np.log10(r.n+1)+.06,str(r.n),ha='center',fontsize=6.2,weight='bold')
        f.text(.88,.57,'FUT8',color=BLUE,weight='bold',fontsize=8);f.text(.88,.38,'Blood eQTL',color=INK,fontsize=6)
        cap='Numbers of planned and evaluable comparisons. The regional colocalization analysis is a parallel analysis in four tissues and therefore has a separate denominator. One blood FUT8 comparison met all three criteria.'
    elif tag=='4o':
        d=read(pa+'Cell state tests').query("state=='Matrix cartilage' and cohort!='PRJCA014236'");data=d[d.signature.isin(['R13 GAG matched','R13 GAG omit loci'])].copy()
        names=list(dict.fromkeys(data.cohort))
        for i,co in enumerate(names):
            q=data[data.cohort==co].set_index('signature').reindex(['R13 GAG matched','R13 GAG omit loci']);a.plot([i-.15,i+.15],q.contrast,color=GREY,lw=.9)
            for j,(xx,r) in enumerate(q.iterrows()):
                a.scatter(i-.15+.30*j,r.contrast,marker='o' if j==0 else 'D',s=24,fc=[TEAL,PINK][j] if r.q_group<.05 else 'white',ec=[TEAL,PINK][j])
        a.set_xticks(range(len(names)),[s.replace('GSE','G').replace('CNP000','C') for s in names]);a.axhline(0,c=GREY,lw=.5);a.set_ylabel('Donor contrast Δ')
        cap='Cartilage-matrix scDRS in six NP cohorts. Circles use the full pathway and diamonds omit genes in the CHST3 and FUT8 ±1-Mb intervals. Filled symbols pass the respective multiple-testing correction.'
    elif tag=='5o':
        d=read('Xu human NP CHST3 values'); e=read('Joyce CHST3 specimens')
        isolated=d.groupby('group').intensity.mean();bulk=e[e.tissue=='NP'].groupby('state').within_protein_z.mean()
        vals=[np.log2(isolated.filter(like='Herniation').iloc[0]/isolated.filter(like='Trauma').iloc[0]),bulk['D']-bulk['H']]
        data=pd.DataFrame({'design':['Isolated cells','Intact NP'],'effect':vals,'unit':['log2 ratio of mean intensities','difference in within-protein standardized means']})
        a.remove()
        for i,row in data.iterrows():
            b=f.add_axes([.10+i*.49,.31,.35,.43]);b.axvline(0,c=GREY,lw=.6);b.plot([0,row.effect],[0,0],c=[TEAL,PINK][i],lw=3);b.scatter(row.effect,0,c=[TEAL,PINK][i],s=24);b.set(yticks=[],xlabel=['log₂ intensity ratio','Standardized difference'][i],xlim=[(-.15,2.4),(-.6,.15)][i]);b.set_title(row.design,fontsize=6.3,loc='left')
        cap='Separate clinical contrasts in isolated NP cells and intact NP tissue retain their native effect scales. These cohorts do not identify a compensatory response or loss of particular cells.'
    elif tag=='6o':
        d=read('Human disc regional ratios');g=read('Gurr regional amounts');rec=[]
        for level,w in g.groupby('level'):
            z=w.set_index('region').cs6_cs4
            if {'NP','AF'}<=set(z.index): rec.append(('Gurr',level,'AF',z.NP/z.AF))
        for (study,st),w in d[d.stratum!='All'].groupby(['study','stratum']):
            z=w.set_index('region').ratio_6S_to_4S
            for r in z.index:
                if r!='NP':rec.append((study,st,r,z.NP/z[r]))
        data=pd.DataFrame(rec,columns=['source','stratum','annular_region','ratio_of_ratios'])
        a.axvline(1,c=GREY,ls='--',lw=.8)
        for i,(s,w) in enumerate(data.groupby('source',sort=False)):
            a.scatter(w.ratio_of_ratios,i+np.linspace(-.18,.18,len(w)),s=16,c=[TEAL,BLUE,PINK][i])
        a.set(yticks=range(3),yticklabels=data.source.unique(),xlabel='(6S:4S) in NP / (6S:4S) in annulus')
        cap='Within-study NP-to-annular ratios of positional ratios. Gurr points are levels from one spine, Martins points use anterior or posterior annulus, and Liu points use age-stratum summaries. No pooled effect was calculated.'
    elif tag in ('7o','S4m'):
        d=read('CHO full matrix');m=d[d.gag_class=='CS_DS'].pivot(index='genotype',columns='analyte',values='value')
        data=m[['D0a4','D0a6','Total']].reset_index();xy=tag=='S4m';a.remove()
        b=f.add_axes([.17,.28,.75,.55]);k=m.loc['Chst3 KI']
        if xy:
            w=m.dropna(subset=['D0a4','D0a6']);b.scatter(w.D0a4,w.D0a6,c=PINK,s=24);b.set(xlabel='Mono-4S (pmol)',ylabel='Mono-6S (pmol)')
            missing=m[m.D0a4.notna()&m.D0a6.isna()];b.plot(missing.D0a4,np.full(len(missing),.03),'|',transform=b.get_xaxis_transform(),color=GREY)
            b.text(.97,.80,'Rug: 6S unquantified',transform=b.transAxes,ha='right',fontsize=6)
        else:
            w=m.Total.dropna().sort_values();b.scatter(w/m.loc['WT','Total'],np.zeros(len(w)),marker='|',c=GREY);b.scatter(k.Total/m.loc['WT','Total'],k.D0a6/k.Total,c=PINK,s=34,label='Chst3 KI');b.set(xlabel='CS/DS total relative to WT',ylabel='Mono-6S / total');b.legend(loc='upper left',fontsize=6)
            b.text(.98,.16,'Rug: quantified pool; 6S not imputed',transform=b.transAxes,ha='right',fontsize=5.8)
        cap='Absolute monosulfated products and quantified CS/DS totals in the CHO genotype panel. Marginal ticks show available values from genotypes lacking a quantified mono-6S. Source dashes were retained as missing.' 
    elif tag=='S10o':
        d=read('Rat screen');data=d[d.rat_symbol.str.upper().isin(['B3GALT6','B3GAT3','SMAD3','COL2A1'])].copy()
        y=np.arange(len(data));a.axvline(0,c=GREY,lw=.65);a.hlines(y,data.ci_low,data.ci_high,color=GREY);a.scatter(data.logFC,y,c=np.where(data.logFC>0,BLUE,PINK));a.set(yticks=y,yticklabels=data.rat_symbol,xlabel='Loaded − control, log₂ protein abundance')
        cap='Four within-event protein contrasts under 200 kPa for 12 h. Intervals describe preparation-level uncertainty within this loading event. Temporal ordering and mediation were not measured.'
    else:
        from edition_extra import more
        from edition_models import model
        return more(tag,f,a) if tag.startswith("S") or tag=="9p" else model(tag,f,a)
    return write(tag,data),cap

