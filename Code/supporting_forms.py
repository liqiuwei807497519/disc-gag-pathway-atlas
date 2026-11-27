from atlas_forms import *

def s1(p):
    d=t('Independent NP peptides');w=d.drop_duplicates(['specimen','gene','sequence'])
    v=pd.crosstab([w.gene,w.sequence],w.specimen).gt(0);counts=v.value_counts()
    f=panel(p,'g',counts.rename('distinct_gene_sequences').reset_index(),'Peptide repertoires in eight independent NP specimens. The upper band shows the 15 most frequent exact specimen-membership patterns, ordered by the number of distinct gene–sequence combinations. The lower dots identify the specimens in top-to-bottom order T058, T060, T079, T082, T084, T092, T105 and T134. All observed patterns and their counts are tabulated.')
    a=layer(f,[.15,.56,.81,.27]);b=layer(f,[.15,.10,.81,.40]);q=counts.head(15);a.vlines(range(len(q)),0,q.values,color=TEAL,lw=2.4);a.set(xticks=[],ylabel='Count',xlim=(-.6,len(q)-.4))
    for i,pattern in enumerate(q.index):
        ids=np.flatnonzero(pattern);b.scatter([i]*len(pattern),range(len(pattern)),s=3,c=NEUTRAL)
        if len(ids):b.vlines(i,ids.min(),ids.max(),color=BLUE,lw=.6);b.scatter([i]*len(ids),ids,s=7,c=BLUE,zorder=2)
    b.set(xlim=(-.6,len(q)-.4),ylim=(len(v.columns)-.5,-.5),xticks=[],yticks=[0,3,7],yticklabels=v.columns[[0,3,7]]);b.spines[:].set_visible(False);b.tick_params(length=0,labelsize=5.6)
    f=panel(p,'h',d[['gene','sequence','specimen','rank1_pass_psms']],'Distribution of rank-one passing spectrum counts across gene–sequence–specimen entries. Each row shows empirical frequencies in fixed bins of log2(1 + PSMs), normalized to the row peak. The white square marks the median and the diamond the 90th percentile.')
    a=layer(f,[.28,.27,.66,.60]);groups=list(d.groupby('gene'));limit=np.ceil(np.log2(1+d.rank1_pass_psms.max()));bins=np.linspace(0,limit,22)
    for i,(gene,x)in enumerate(groups):
        v=np.log2(1+x.rank1_pass_psms);h,_=np.histogram(v,bins=bins);a.fill_between(bins[:-1],i,i+.72*h/max(h),step='post',color=PALETTE[i%len(PALETTE)],alpha=.86)
        a.scatter(np.quantile(v,.5),i+.10,s=10,c='white',marker='s',ec=INK,lw=.35,zorder=3);a.scatter(np.quantile(v,.9),i+.1,s=10,c=INK,marker='D',lw=0,zorder=3)
    a.set(xlabel='log₂(1 + PSMs)',yticks=range(len(groups)),yticklabels=[x for x,_ in groups]);a.tick_params(labelsize=5.6)

def s2(p):
    d=ext('matched genes');summary=ext('matched summary')
    v=d[d.selected200.eq(True)&d.endpoint_eligible.eq(True)].merge(summary[['source','endpoint','rho_B3GAT3']],on=['source','endpoint'],validate='many_to_one')
    f=panel(p,'h',v[['source','endpoint','gene','rho_with_endpoint','rho_B3GAT3']],'Within-cohort distributions of correlations for matched comparison genes. Half-ridges use the same fixed correlation bins, with ACAN above the row baseline and COL2A1 below it. Each diamond marks the observed B3GAT3 correlation for that endpoint. The two distributions are scaled separately to their peak.')
    a=layer(f,[.21,.24,.74,.60]);keys=sorted(v.source.unique());edges=np.linspace(-1,1,26)
    for i,source in enumerate(keys):
        for ep,sgn,col in [('ACAN',1,TEAL),('COL2A1',-1,RED)]:
            q=v[(v.source==source)&(v.endpoint==ep)];vals=q.rho_with_endpoint.dropna()
            if vals.empty:continue
            h,_=np.histogram(vals,bins=edges);a.fill_between((edges[1:]+edges[:-1])/2,i,i+sgn*.46*h/max(1,max(h)),color=col,step='mid',lw=.1)
            a.scatter(q.rho_B3GAT3.iloc[0],i+sgn*.14,c=INK,marker='D',s=8)
    a.set(xlim=(-1,1),yticks=range(len(keys)),yticklabels=[k.replace('GSE','G').replace('CNP','C').replace('PRJCA','P')for k in keys],xlabel='Spearman ρ');a.tick_params(labelsize=5.6)
    txt(f,.27,.89,'ACAN',color=TEAL,weight='bold');txt(f,.62,.89,'COL2A1',color=RED,weight='bold')
    q=old('S2','e',True);f=panel(p,'e',q,'CHST3–ACAN rank correlation in each cohort under the original four adjustment models. Each column is one cohort. Circle area is proportional to the absolute correlation; colour and filled versus hollow markers encode sign. A cross marks unavailable estimates.')
    a=layer(f,[.20,.35,.76,.49]);m=q.T
    for i,row in enumerate(m.to_numpy()):
        for j,x in enumerate(row):
            if np.isfinite(x):a.scatter(j,i,s=75*abs(x),fc=TEAL if x>=0 else 'white',ec=TEAL if x>=0 else RED,lw=.75)
            else:a.scatter(j,i,c=G,marker='x',s=9,lw=.6)
    a.set(ylim=(len(m)-.5,-.5),xlim=(-.6,len(q)-.4),yticks=range(len(m)),yticklabels=m.index,xticks=range(len(q)),xticklabels=[v.replace('GSE','G').replace('CNP','C').replace('PRJCA','P')for v in q.index]);a.tick_params(length=0,labelsize=5.6);a.spines[:].set_visible(False);txt(f,.26,.89,'● Positive',color=TEAL);txt(f,.62,.89,'○ Negative',color=RED)

def s3(p):
    from assay_signatures import rescue
    rescue(p)
    d=old('S3','j',True);v=d.pivot(index='sample',columns='field',values='value')[['five_mer','six_mer']];f=panel(p,'j',d,'Relative precursor-ion fractions for bikunin urinary products. Each horizontal row is a source sample; the two columns distinguish the five-mer and six-mer ions and filled area gives the reported fraction. A cross denotes a source entry without a numerical fraction.')
    a=layer(f,[.34,.29,.60,.55]);hues=[TEAL,RED,BLUE]
    for i,(k,rr)in enumerate(v.iterrows()):
        for j,x in enumerate(rr):
            if np.isfinite(x):a.scatter(j,i,s=125*x/100+1,fc=hues[j%3],ec='white',lw=.4)
            else:a.scatter(j,i,marker='x',s=10,c=G)
    a.set(yticks=range(len(v)),yticklabels=[str(g).replace(' (',' ').replace(')','').replace(', F','').replace('HSC3 Father','Father')for g in v.index],xticks=range(len(v.columns)),xticklabels=[str(k).replace('_',' ')for k in v],xlim=(-.5,len(v.columns)-.5),ylim=(len(v)-.5,-.5));plt.setp(a.get_xticklabels(),rotation=24,ha='right',rotation_mode='anchor');a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=5.6)
    d=ext('initiator retention');fields=['enzyme','variant','concentration_uM','retention_percent'];f=panel(p,'i',d[fields],'Substrate recognition fingerprints for EXTL3 and CSGALNACT2. Signed dots across concentrations show rate relative to the matched parent acceptor. Area encodes absolute retention, capped at 110%; hollow squares denote negative source means. Enzymes retain separate rows for each variant.')
    v=d.pivot(index=['enzyme','variant'],columns='concentration_uM',values='retention_percent');a=layer(f,[.33,.26,.62,.60])
    for i,((en,var),rr)in enumerate(v.iterrows()):
        for j,x in enumerate(rr):
            if np.isfinite(x):a.scatter(j,i,s=2+.55*min(abs(x),110),marker='o' if x>=0 else 's',fc=(TEAL if en=='EXTL3' else RED) if x>=0 else 'white',ec=TEAL if en=='EXTL3' else RED,lw=.5)
    labs=[('E'if en=='EXTL3'else'C')+'·'+va.replace('BETA-','')for en,va in v.index];a.set(yticks=range(len(labs)),yticklabels=labs,xticks=range(len(v.columns)),xticklabels=[f'{x:g}' for x in v.columns],ylim=(len(v)-.5,-.5),xlim=(-.65,len(v.columns)-.35),xlabel='Acceptor (µM)');a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=5.6)

def s4(p):
    d=old('S4','i',True);u=d.set_index('retention_min').drop(columns='source_row');w=u.loc[(u.index>=23)&(u.index<=35)];z=w/w.max()
    f=panel(p,'i',z,'RP-UPLC fingerprints for two controls, WT and four CHPF/CHPF2 dKO clones. Each 23–35 min chromatogram is divided by its own window maximum. Filled positive excursions and the overlaid trace preserve the individual peak shapes. The normalized curves describe retention patterns.')
    a=layer(f,[.25,.26,.70,.61]);colors=[G,GOLD,TEAL,BLUE,PURPLE,RED,'#835A77']
    for j,k in enumerate(z):
        y=z[k];a.fill_between(z.index,j,j+.88*y.clip(lower=0),fc=colors[j],lw=0);a.plot(z.index,j+.88*y,c=colors[j],lw=.63)
    a.set(xlim=(23,35),yticks=range(len(z.columns)),yticklabels=[str(x).replace('ChABC_only','Reagent').replace('CS_std','CS std') for x in z],xlabel='Retention (min)');a.tick_params(labelsize=5.6)
    z=old('S4','g',True);z['slot']=z.groupby('family',sort=False)['construct'].transform(lambda col:pd.factorize(col,sort=False)[0]);m=z.pivot(index=['family','source_experiment'],columns='slot',values='percent_WT')
    f=panel(p,'g',m,'The three source experiments are shown separately for each polymerase family and construct. Colour is cellular CS as a percentage of WT, with saturation at 100%. Construct order follows the source, from WT cells and dKO to WT rescue and four catalytic-site substitutions.')
    a=layer(f,[.24,.28,.71,.60]);im=cells(a,m,['WT','dKO','Res.','1','2','3','4'],[('S1' if n=='CHSY1' else 'S3')+'·'+str(i) for n,i in m.index],(0,100),SEA)
    a.axhline(2.5,c='white',lw=1.4);scalebar(f,im,[.39,.12,.31,.032],[0,100],'% WT')
    d=old('S4','d',True); f=panel(p,'d',d,'CS/DS and HS totals in the same CHO genotypes. Background bands give ranges of combined amount in pmol (boundaries 25, 100, 400 and 1,600). WT is the diamond; both axes use log10(1 + pmol) to display the individual measured totals.')
    a=layer(f,[.22,.27,.72,.59]);x=np.log10(1+d.CS_DS);y=np.log10(1+d.HS);lo=0;hi=np.ceil(max(x.max(),y.max()));grid=np.linspace(lo,hi,90);X,Y=np.meshgrid(grid,grid)
    a.contourf(X,Y,10**X+10**Y-2,levels=[0,25,100,400,1600,10000],colors=['#F8F8EF','#E2EFE6','#C7E0DC','#9EC6CC','#82B0C2'])
    a.scatter(x,y,fc=TEAL,ec='white',lw=.45,s=13);a.scatter(x.loc['WT'],y.loc['WT'],c=RED,s=28,marker='D');a.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='log₁₀(1 + CS/DS pmol)',ylabel='log₁₀(1 + HS pmol)')

def s5(p):
    d=t('Dissected NP AF pseudobulk');q=d.pivot(index=['gene','donor'],columns='tissue',values='log2CPM1');q['delta']=q.NP-q.AF
    m=q.delta.unstack().loc[old('S5','k',True).index];f=panel(p,'k',m,'Measured within-donor NP-minus-AF expression for the seven genes in 11 dissected donors. Every tile connects the two compartments from one donor. Saturation is at ±3 log2 expression units.')
    a=layer(f,[.14,.22,.78,.65]);im=cells(a,m,list(m.columns),m.index,(-3,3));a.tick_params(labelsize=5.6);txt(f,.17,.89,'NP − AF',weight='bold');norm_key(f,[.61,.91,.18,.025],-3,3,BAL,None)
    d=t('Workbook Focal human peptides');d=d.query('intensity>0').dropna(subset=['identification']);source=old('S5','e',True);d=d[d.gene.isin(source.index)].copy();d['log2I']=np.log2(d.intensity)
    f=panel(p,'e',d[['gene','run','identification','log2I']],'Full distributions of positive peptide log2 intensities in each source identification mode. Fixed-bin half-ridges show tandem-MS identifications above and matching below each gene baseline. Ridge height is normalized separately within each distribution.')
    a=layer(f,[.18,.27,.77,.59]);keys=list(source.index);edges=np.linspace(d.log2I.min(),d.log2I.max(),32)
    for i,g in enumerate(keys):
        for lab,sgn,col in [('By MS/MS',1,TEAL),('By matching',-1,RED)]:
            v=d.loc[(d.gene==g)&(d.identification==lab),'log2I'];h,_=np.histogram(v,bins=edges)
            if h.max():a.fill_between(edges[:-1],i,i+sgn*.62*h/h.max(),step='post',color=col)
    a.set(yticks=range(len(keys)),yticklabels=keys,xlabel='Peptide log₂ intensity');a.tick_params(labelsize=5.6);txt(f,.23,.89,'MS/MS',color=TEAL);txt(f,.64,.89,'Matching',color=RED)

def s6(p):
    from assay_signatures import variants
    variants(p)
    d=old('S6','e',True);f=panel(p,'e',d,'Each bubble is one retained FinnGen credible set. The horizontal coordinate is member count on a logarithmic axis and the vertical coordinate is posterior fraction in eligible NP peaks. Bubble area scales with the posterior mass in those peaks; hollow symbols denote zero overlap.')
    a=layer(f,[.17,.28,.79,.55]);sel=d.mass_in_NP_peak>0;a.scatter(d.members[~sel],d.fraction[~sel],facecolors='none',edgecolors=G,s=11,lw=.5);a.scatter(d.members[sel],d.fraction[sel],s=8+140*d.mass_in_NP_peak[sel],c=d.fraction[sel],cmap=SEA,edgecolor=INK,lw=.4);a.set(xscale='log',xlabel='Credible-set members',ylabel='Mass fraction in peak');a.tick_params(labelsize=5.6)
    c=t('contact_CS_gene_pairs');m=t('model_CS_gene_pairs');A=set(zip(c.source_cs_id,c.gene_id));B_=set(zip(m.source_cs_id,m.gene_id));rows=[(cs,g,(cs,g)in A,(cs,g)in B_) for cs,g in sorted(A|B_)];df=pd.DataFrame(rows,columns=['credible_set','gene','contact','model'])
    f=panel(p,'c',df,'Every square represents a unique credible-set–gene nomination. Contact-only, shared and model-only nominations are grouped and coloured separately. Repeated nominations for the same gene in distinct credible sets remain separate.')
    aa=layer(f,[.11,.14,.78,.72]);bare(aa);counts=[len(A-B_),len(A&B_),len(B_-A)];height=0
    labels=['Contact','Shared','Model']
    for n,col,k in zip(counts,[BLUE,RED,GOLD],labels):
        yy,xx=np.divmod(np.arange(n),8);aa.scatter(xx,yy+height,s=12,c=col,marker='s',lw=0)
        aa.text(3.5,height-.92,f'{k} · {n}',ha='center',fontsize=6.2,weight='bold',color=col);height+=int(yy.max())+3.6
    aa.set(xlim=(-1.5,8.5),ylim=(height-1,-2.1))

def s7(p):
    d=old('S7','f',True);names=sorted(set(d.gene1)|set(d.gene2));f=panel(p,'f',d,'Pairwise within-group protein correlations across the six rat preparations after removal of group means. All pairs are plotted as circular chords. Blue encodes negative correlation, red positive, with width proportional to |r|. The three pressure preparations shared one loading event.')
    a=layer(f,[.09,.15,.83,.70]);bare(a);th=np.pi/2+np.arange(len(names))*2*np.pi/len(names);pos={g:(np.cos(v),np.sin(v))for g,v in zip(names,th)}
    for row in d.sort_values('within_group_r',key=lambda x:x.abs()).itertuples():
        x,y=pos[row.gene1];u,v=pos[row.gene2];r=row.within_group_r
        curve(a,(x,y),(.32*x,.32*y),(.32*u,.32*v),(u,v),color=RED if r>0 else BLUE,lw=.15+1.65*abs(r),alpha=.15+.59*abs(r))
    for g,(x,y) in pos.items():
        a.scatter(x,y,s=15,c=INK,ec='white',lw=.5);a.text(1.10*x,1.15*y,g,fontsize=5.6,ha='center' if abs(x)<.15 else 'left' if x>0 else 'right',va='center')
    a.set(xlim=(-1.78,1.78),ylim=(-1.42,1.42));txt(f,.22,.08,'− r',color=BLUE,weight='bold');txt(f,.65,.08,'+ r',color=RED,weight='bold')
    d=old('S7','i',True);m=d.pivot_table(index='assay_label',columns=['treatment','donor'],values='log2_ratio',aggfunc='first',dropna=True)
    f=panel(p,'i',m,'Individual donor–stimulus responses in the human NP phosphoprotein source table. Each column is one observed donor–treatment combination and each row is one assay. Colour gives the within-donor log2 treated/control ratio, saturated at ±1. Group widths reflect the number of donor profiles in each treatment.')
    a=layer(f,[.21,.21,.74,.62]);im=cells(a,m,None,None,(-1,1));i0=0
    for label,n in m.T.groupby(level=0,sort=False).size().items():
        short={'Pam2CSK4-100ng/ml':'Pam2','IL1β-1ng/ml':'IL1β 1 ng','IL1β-100pg/ml':'IL1β 100 pg','H2O2 - 50 uM':'H₂O₂'}.get(label,label);txt(f,.21+.74*(i0+n/2)/m.shape[1],.85,short,ha='center',fontsize=5.6)
        if i0:a.axvline(i0-.5,c='white',lw=1)
        i0+=n
    ix=[0,5,10,15,20];a.set_yticks(ix,m.index[ix],fontsize=5.6);scalebar(f,im,[.38,.12,.31,.025],[-1,0,1])
def draw(p):
    {'S1':s1,'S2':s2,'S3':s3,'S4':s4,'S5':s5,'S6':s6,'S7':s7}[p.n](p)

