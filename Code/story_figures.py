"""Disease locus selection, human-disc chemistry, positional assays and pressure proteomics."""
from atlas_forms import *
from matplotlib.patches import Rectangle
from atlas_ink import ordered_sites

def clinical(p):
    p.tiles['h'][0].axes[0].set_ylabel('PIP mass',fontsize=5.6,labelpad=.2)
    p.tiles['h'][0].axes[0].set_position([.15,.22,.81,.66])
    original=old(3,'k').iloc[:,0]
    data=pd.DataFrame({'diagnosis':['Dorsalgia','Disc disorder'],'cases':[119100,58854],
                       'controls':[909847,922958],'odds_ratio':[original['Dorsalgia'],original['Disc disorder']],
                       'P':[2.27e-16,1.57e-39],'allele':'rs1871452-T','doi':'10.1038/s41467-022-28167-1'})
    f=panel(p,'k',data,'Published four-country GWAS of clinician-coded dorsalgia and intervertebral disc disorder (Bjornsdottir et al.). The same rs1871452-T allele at the CHST3 3′ UTR was associated with lower odds of both diagnoses. The numbers at left are cases. The axis shows odds ratios for the T allele.')
    a=layer(f,[.43,.37,.52,.39]);a.axvline(1,c=G,lw=.8,ls='--')
    for j,r in enumerate(data.itertuples()):
        y=1-j;a.plot([r.odds_ratio,1],[y,y],c=[BLUE,TEAL][j],lw=1)
        a.scatter(r.odds_ratio,y,c=[BLUE,TEAL][j],s=28,marker=['o','D'][j],ec='white',lw=.6,zorder=3)
        a.annotate(f'{r.odds_ratio:.3f}',(r.odds_ratio,y),xytext=(0,4),textcoords='offset points',ha='center',color=INK,fontsize=6.4,weight='bold')
        txt(f,.04,.655-.27*j,r.diagnosis,weight='bold');txt(f,.25,.655-.27*j,f'{r.cases:,}',color=G)
    a.set(yticks=[],ylim=(-.32,1.58),xlim=(.895,1.012),xticks=[.90,.95,1],xlabel='Odds ratio per T allele')
    txt(f,.04,.855,'rs1871452-T',fontsize=7.4,weight='bold');txt(f,.29,.855,'Cases',fontsize=5.8,color=G)

def disc(p):
    d=t('Gurr regional amounts');levels=d.level.drop_duplicates().tolist();af=d.query("region=='AF'").set_index('level').loc[levels];np_=d.query("region=='NP'").set_index('level').loc[levels]
    six=np_.cs6_nmol_mg/af.cs6_nmol_mg;four=np_.cs4_nmol_mg/af.cs4_nmol_mg
    m=pd.DataFrame({'AF_6S':af.cs6_nmol_mg,'NP_6S':np_.cs6_nmol_mg,'AF_4S':af.cs4_nmol_mg,'NP_4S':np_.cs4_nmol_mg,'6S_fold':six,'4S_fold':four,'ratio_fold':six/four})
    f=panel(p,'d',m,'Paired regional chemistry in a single human spine (Gurr et al., Table 4). The horizontal position of each level gives its NP-to-AF fold contrast for 4S and the vertical position its fold contrast for 6S, both on log2 coordinates. Above the diagonal, 6S is enriched more than 4S. At L2/3 the enlarged paired readout gives both absolute amounts in nmol per mg dry tissue and the resulting positional ratio. Amounts are derived from the reported disaccharide pool and molar fractions.')
    a=layer(f,[.15,.45,.78,.43]);x=np.log2(four);y=np.log2(six);lim=(-.25,3.2);a.fill_between(lim,lim,lim[1],color='#E7F2EF');a.fill_between(lim,lim[0],lim,color='#F7E5E4');a.plot(lim,lim,c=G,lw=.8)
    ids={'L2/3':(-1,-10),'L3/4':(-6,6),'T9/10':(4,5),'L5/S1':(-4,4)}
    for name in six.dropna().index:
        high=name=='L2/3';a.scatter(x[name],y[name],c=RED if high else TEAL,marker='D' if high else 'o',s=36 if high else 19,ec='white',lw=.6)
        if name in ids:a.annotate(name,(x[name],y[name]),xytext=ids[name],textcoords='offset points',fontsize=5.8,color=RED if high else INK,ha='center')
    a.set(xlim=lim,ylim=lim,xticks=[0,1,2,3],yticks=[0,1,2,3],xticklabels=['1','2','4','8'],yticklabels=['1','2','4','8'],xlabel='4S amount · NP/AF (fold)',ylabel='6S amount · NP/AF (fold)')
    txt(f,.15,.92,'One human spine',weight='bold');txt(f,.58,.92,'7 complete levels',color=G)
    x0=[.08,.34,.55,.77]
    for k,h in enumerate(['L2/3','AF','NP','NP/AF']):txt(f,x0[k],.245,h,fontsize=6.25,weight='bold',color=G)
    for yy,lab,col,u,v,fold in [(.17,'Mono-6S',TEAL,af.cs6_nmol_mg,np_.cs6_nmol_mg,six),(.102,'Mono-4S',RED,af.cs4_nmol_mg,np_.cs4_nmol_mg,four),(.033,'6S:4S',INK,af.cs6_cs4,np_.cs6_cs4,six/four)]:
        for k,st in enumerate([lab,f'{u["L2/3"]:.2f}',f'{v["L2/3"]:.2f}',f'{fold["L2/3"]:.2f}×']):
            txt(f,x0[k],yy,st,color=col,weight='bold' if k in [0,3] else 'normal',fontsize=6.4 if k!=3 else 8)
    # Co-availability of both percentages permits the positional ratio even if dry mass is absent.
    rel=pd.DataFrame({'AF':af.cs6_cs4,'NP':np_.cs6_cs4,'AF_pool':af.total_nmol_mg_dry,'NP_pool':np_.total_nmol_mg_dry})
    f=panel(p,'j',rel,'Absolute regional 6S:4S ratios across the nine sampled levels. Both regions have reported molar percentages at eight levels, including L1/2, where the AF dry-mass total is unavailable. A grey cell marks a missing ratio.')
    a=layer(f,[.18,.30,.76,.48]);im=cells(a,rel[['AF','NP']].T,None,['AF','NP'],(0,14),SEA);idx=[0,2,4,5,8];a.set_xticks(idx,[levels[i]for i in idx],rotation=36,ha='right',rotation_mode='anchor',fontsize=5.6)
    norm_key(f,[.37,.12,.28,.024],0,14,SEA,None);txt(f,.69,.10,'6S:4S',fontsize=5.8)
    # Published component scores; observation numbers in Table 5 are not treated as donor IDs.
    z=t('Liu regional scores').copy();z['region']=z.observation.str.split().str[0];isnp=z.region.eq('NP')
    f=panel(p,'k',z,'Regional glycan profiles from an independent human disc LC–MS study (Liu et al., Table 5). The projection displays the published PC1 and PC2 scores of 28 source observations in seven anatomical regions. All four NP observations are shown individually. Observation numbers are source labels.')
    a=layer(f,[.25,.23,.68,.60]);a.axhline(0,c=NEUTRAL,lw=.6);a.axvline(0,c=NEUTRAL,lw=.6)
    for key,col,mk in [('AI','#6DA5AC','o'),('AO','#265E78','o'),('LI','#BC9D6D','s'),('LO','#977B55','s'),('PI','#9A8FAE','^'),('PO',PURPLE,'^'),('NP',RED,'D')]:
        sub=z[z.region==key];a.scatter(sub.PC1,sub.PC2,s=23 if key=='NP'else 14,c=col,marker=mk,ec='white',lw=.4); 
    a.set(xlabel='Regional PC1',ylabel='Regional PC2');txt(f,.16,.89,'NP',color=RED,weight='bold');txt(f,.36,.89,'Anterior',color=BLUE,fontsize=5.6);txt(f,.62,.89,'Lateral',color='#977B55',fontsize=5.6);txt(f,.62,.82,'Posterior',color=PURPLE,fontsize=5.6)
    z=t('Liu regional loadings');m=z.set_index('variable')[['PC1','PC2','PC3']]
    f=panel(p,'m',z,'Published regional principal-component coefficients for the CS, HA and HS variables in five donor profiles (Liu et al., Table 4). Each column represents one reported component and each row one donor-by-GAG variable. The plotted signed coefficients retain the orientation of the source model.')
    a=layer(f,[.27,.20,.64,.65]);im=cells(a,m,m.columns,None,(-.5,.5));a.set_yticks([2,7,12],['CS','HA','HS'],fontsize=5.6)
    for y0 in [4.5,9.5]:a.axhline(y0,c='white',lw=1.3)
    scalebar(f,im,[.35,.085,.40,.026],[-.5,.5],None);txt(f,.21,.89,'5 profiles per GAG',fontsize=5.7)

def engineered(p):
    d=t('CHO full matrix');genes=list(d.genotype.drop_duplicates());cs=d[d.gag_class.eq('CS_DS')];codes=list(cs.loc[cs.analyte.ne('Total'),'analyte'].drop_duplicates())
    cs_matrix=cs.pivot(index='genotype',columns='analyte',values='value').reindex(genes);classes=d[d.analyte.eq('Total')].pivot(index='genotype',columns='gag_class',values='value').reindex(genes)
    f=panel(p,'c',d,'Complete source GAGOme data cover 697 entries across 41 genotypes and 17 analytes or totals. The paired blocks name every genotype. In the CS/DS product columns, colour encodes log10(1 + pmol). Within each quantified cell, white dot area is proportional to the product fraction of the genotype’s CS/DS total. Grey cells indicate an unavailable amount. The adjacent CS/DS and HS tracks give absolute class totals on a common log scale. Chst3 KI is outlined. The full HS analyte series appears in Supplementary Fig. S4.')
    max_measure=np.nanmax(cs_matrix[codes].to_numpy());totmax=np.ceil(np.log10(1+classes.max().max()))
    for idx,rows in enumerate([genes[:21],genes[21:]]):
        left=.19+idx*.49;w=.19
        a=layer(f,[left,.22,w,.625]);v=cs_matrix.loc[rows]
        for i,g in enumerate(rows):
            if g=='Chst3 KI':a.axhspan(i-.47,i+.47,fc='#FFE6EC',zorder=-3)
            for j,k in enumerate(codes):
                x=v.at[g,k];den=v.at[g,'Total']
                if pd.isna(x):a.add_patch(Rectangle((j-.49,i-.48),.98,.96,fc='#DCDDE2',ec='white',lw=.2));continue
                share=x/den if pd.notna(den) and den>0 else np.nan
                a.add_patch(Rectangle((j-.49,i-.48),.98,.96,fc=SEA(np.log10(1+x)/np.log10(1+max_measure)),ec='white',lw=.17))
                if np.isfinite(share) and share>0:
                    a.scatter(j,i,s=31*min(1,share),fc='white',ec=INKBLUE,lw=.36)
                if g=='Chst3 KI' and k=='D0a6':
                    a.add_patch(Rectangle((j-.48,i-.47),.96,.94,fill=False,ec=RED,lw=1.4))
        a.set(xlim=(-.5,len(codes)-.5),ylim=(len(rows)-.5,-.5),yticks=range(len(rows)),yticklabels=rows,xticks=range(len(codes)),xticklabels=codes);a.tick_params(length=0,pad=.45,labelsize=5.6);a.spines[:].set_visible(False)
        plt.setp(a.get_xticklabels(),rotation=65,ha='right',rotation_mode='anchor')
        for tx in a.get_yticklabels():
            if tx.get_text()=='Chst3 KI':tx.set_color(RED);tx.set_weight('bold')
        b=layer(f,[left+w+.009,.22,.045,.625]);im=cells(b,np.log10(1+classes.loc[rows,['CS_DS','HS']]),['CS','HS'],None,(0,totmax),SEA);plt.setp(b.get_xticklabels(),rotation=65,ha='right',rotation_mode='anchor')
    txt(f,.05,.925,'CHO cells',fontsize=7.2,weight='bold');txt(f,.29,.924,'41 genotypes',color=G);txt(f,.55,.92,'Chst3 KI   47.1 pmol   ·   67.6% mono-6S',weight='bold',color=RED,fontsize=6.6)
    txt(f,.06,.128,'White dot area   product fraction',fontsize=5.8)
    norm_key(f,[.10,.081,.20,.015],0,np.log10(1+max_measure),SEA,None);txt(f,.35,.069,'log₁₀(1 + pmol)',fontsize=5.8)
    scalebar(f,im,[.55,.08,.16,.015],[0,totmax]);txt(f,.75,.069,'log₁₀(1 + total pmol)',fontsize=5.6)
    z=t('van Roij matched readouts');r=z.query("assay=='Fibroblast product'").set_index('member')
    f=panel(p,'b',r,'4S and 6S products in fibroblasts from the same p.Leu286Pro family as the enzyme assay. Horizontal position gives 4S and vertical position gives 6S on log10 scales. Open downward triangles mark the strict 6S upper limit of 1 pmol/mg protein. Parental values are directly quantified.')
    a=layer(f,[.21,.30,.72,.53]);lo=.40
    for i,(g,row) in enumerate(r.iterrows()):
        val=row.six if np.isfinite(row.six) else row.upper_limit;c=BLUE if i<2 else RED
        a.scatter(row.four,val,s=23,marker=['o','D','v','v'][i],edgecolors=c,facecolors=c if i<2 else 'white',lw=.85)
        if i>=2:a.vlines(row.four,.52,val,colors=c,lw=.65)
        a.annotate(g.replace('Sibling ','S'),(row.four,val),xytext=(0,5 if i!=0 else -8),textcoords='offset points',ha='center',fontsize=5.6)
    a.set(xscale='log',yscale='log',xlim=(1900,11000),ylim=(lo,12000),xticks=[2500,5000,9000],xticklabels=['2,500','5,000','9,000'],yticks=[1,100,10000],yticklabels=['1','100','10,000'],xlabel='4S (pmol/mg)',ylabel='6S (pmol/mg)');a.minorticks_off()

