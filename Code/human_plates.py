from atlas_forms import *

def genetic(p):
    from genome_orbit import draw
    draw(p)
    d=t('FG members').sort_values(['source_cs_id','cs_specific_prob'],ascending=[True,False]).copy()
    d['rank']=d.groupby('source_cs_id').cumcount()+1
    d['cumulative']=d.groupby('source_cs_id').cs_specific_prob.cumsum()
    ids=d.groupby('source_cs_id').cs_specific_prob.max().sort_values(ascending=False).index
    f=panel(p,'h',d[['source_cs_id','v','rank','cs_specific_prob','cumulative']],
            'Ranked variant posterior mass within each of 48 credible sets. Each mosaic column is a set. Coloured segments are individual variants, from strongest at the base to weakest at the top. The black contour gives the cumulative mass for the five highest-ranked members or all members when fewer than five were retained. Columns are ordered by the lead probability.')
    a=layer(f,[.085,.22,.89,.66]);tops=[]
    for j,i in enumerate(ids):
        q=d[d.source_cs_id.eq(i)]
        lo=0
        for rank,v,cum in q[['rank','cs_specific_prob','cumulative']].itertuples(index=False):
            col=RED if rank==1 else (TEAL if rank<=5 else BLUE)
            a.fill_between([j-.47,j+.47],[lo,lo],[cum,cum],color=col,edgecolor='white',linewidth=.12)
            lo=cum
        tops.append(q.iloc[min(5,len(q))-1].cumulative)
    a.step(range(len(ids)),tops,where='mid',color=INK,lw=.7)
    a.set(xlim=(-.6,len(ids)-.4),ylim=(0,1.01),xlabel='48 credible sets · ordered by lead probability',ylabel='Posterior mass')
    for x,name,col in [(.14,'Lead',RED),(.31,'Ranks 2–5',TEAL),(.58,'Later ranks',BLUE)]:txt(f,x,.90,name,color=col,weight='bold')
    q=t('Primary H4');z=t('Joint QTL priors');v=z.copy();v['H0–2']=v[['H0','H1','H2']].sum(axis=1)
    f=panel(p,'e',v[['tissue','p1','p2','p12','sdY','H0','H1','H2','H3','H4','H0–2']],
            'Joint-tissue colocalization under the archived prior and scale settings. Triangle vertices are H0–H2 combined, H3 and H4. Hollow symbols show sensitivity settings and filled symbols the primary estimates. The aligned stripes give all five primary posterior probabilities in H0-to-H4 order.')
    a=layer(f,[.04,.10,.49,.77]);bare(a);a.set(xlim=(-.12,1.12),ylim=(-.18,1.07))
    tri=np.array([[0,0],[1,0],[.5,.87]])
    a.add_patch(Polygon(tri,fc='#EFF4F5',ec=G,lw=.6))
    for k in [.25,.5,.75]:
        a.plot([.5*k,1-.5*k],[.87*k]*2,color='white',lw=.7)
    for i,(tissue,sub) in enumerate(z.groupby('tissue',sort=True)):
        b=q[q.tissue.eq(tissue)].iloc[0];color=PALETTE[i]
        a.scatter(sub.H3+.5*sub.H4,.87*sub.H4,s=10,facecolors='none',edgecolors=color,linewidth=.65)
        a.scatter(b.H3+.5*b.H4,.87*b.H4,c=color,s=17,marker=['o','D','s','^'][i],edgecolors=INK,lw=.35)
    for x,y,st in [(0,-.095,'H0–2'),(1,-.095,'H3'),(.5,.98,'H4')]:a.text(x,y,st,fontsize=5.6,ha='center')
    a=layer(f,[.63,.23,.33,.60]);cols=['H0','H1','H2','H3','H4'];v=q.set_index('tissue').loc[sorted(q.tissue),cols]
    cells(a,v,None,[tissue_short(s) for s in v.index],(0,1),SEA)
    a.set_xticks([0,4],['H0','H4']);a.tick_params(labelsize=5.6)
    for i,label in enumerate(a.get_yticklabels()):label.set_color(PALETTE[i]);label.set_weight('bold')
    m=old(3,'n',True)
    f=panel(p,'n',m,'Unphased joint genotype counts in 99 Finnish reference individuals. Column width is the insertion-dosage frequency. Each column is divided by rs4148941-A dosage, so the rectangle area represents the joint frequency. The printed integers are person counts.')
    a=layer(f,[.10,.24,.85,.64]);summ=m.sum(axis=0);x=0
    for j,k in enumerate(m.columns):
        w=summ[k]/m.to_numpy().sum();bottom=0
        for i,v in enumerate(m[k]):
            h=v/summ[k]
            if v:
                a.add_patch(mpl.patches.Rectangle((x,bottom),w,h,fc=[BLUE,TEAL,RED][i],ec='white',lw=.6))
                if w*h>.026:a.text(x+w/2,bottom+h/2,str(v),ha='center',va='center',fontsize=7,color='white',weight='bold')
            bottom+=h
        a.text(x+w/2,-.065,k,ha='center',va='top',fontsize=6);x+=w
    a.set(xlim=(0,1),ylim=(0,1),xticks=[],yticks=[]);bare(a);txt(f,.125,.048,'Insertion dosage 0 → 2',weight='bold')
    for i,col in enumerate([BLUE,TEAL,RED]):txt(f,.51+i*.145,.049,'A='+str(i),color=col,weight='bold')
    d=old(3,'m',True);f=panel(p,'m',d,'Allele frequency and signed effect for credible-set memberships. The hexagonal field counts membership rows in each frequency–effect bin on a logarithmic colour scale. Rings identify posterior probabilities of at least 0.10.');a=layer(f,[.15,.28,.69,.61]);v=d.dropna(subset=['maf','beta'])
    im=a.hexbin(v.maf,v.beta,gridsize=(36,13),mincnt=1,bins='log',cmap=SEA,linewidths=0)
    h=v[v.cs_specific_prob>=.10];a.scatter(h.maf,h.beta,facecolors='none',edgecolors=RED,lw=.5,s=11)
    a.set(xlabel='Minor allele frequency',ylabel='Allelic effect');a.axhline(0,c=G,ls=':',lw=.45)
    cb=f.colorbar(im,cax=layer(f,[.885,.36,.024,.42]));cb.ax.tick_params(labelsize=5.6);txt(f,.844,.83,'Count',fontsize=5.6)

def cell_disc(p):
    from assay_signatures import donor_detection
    donor_detection(p)
    d=t('NP feature counts').copy()
    d['detected']=np.select([(d.CHST3>0)&(d.ACAN>0),d.CHST3>0,d.ACAN>0],['Both','CHST3','ACAN'],default='Neither')
    order=['Neither','ACAN','CHST3','Both'];f=panel(p,'c',d.groupby(['donor_id','detected']).size().rename('cells'),
        'Dissected NP cells in their source embedding. Grey marks cells expressing neither gene, blue ACAN only, amber CHST3 only, and magenta both. Dual-positive cells are drawn last. The four-part strip below gives the actual proportions among 54,687 cells.')
    a=layer(f,[.015,.20,.975,.72]);bare(a);cols=[NEUTRAL,BLUE,GOLD,RED]
    for cat,col in zip(order,cols):
        v=d[d.detected.eq(cat)];a.scatter(v.UMAP1,v.UMAP2,s=.47 if cat!='Both' else .75,c=col,lw=0,alpha=.78,rasterized=True)
    txt(f,.09,.13,'ACAN',color=BLUE,weight='bold');txt(f,.38,.13,'CHST3',color=GOLD,weight='bold');txt(f,.73,.13,'Both',color=RED,weight='bold')
    a=layer(f,[.065,.053,.87,.035]);cum=0
    for cat,col in zip(order,cols):
        part=d.detected.eq(cat).mean();a.axvspan(cum,cum+part,fc=col);cum+=part
    bare(a)
    m=old(4,'g');f=panel(p,'g',m,'Within-donor NP-minus-AF CHST3 contrasts in each of three series. Steps give the empirical distribution and a short rug marks each observed donor. Dotted lines indicate zero contrast and the median probability.');a=layer(f,[.25,.28,.70,.60])
    for (name,v),col in zip(m.items(),[TEAL,RED,BLUE]):
        x=np.sort(v.dropna().values);a.step(x,np.arange(1,len(x)+1)/len(x),where='post',color=col,lw=1.15,label=name)
        a.scatter(x,np.repeat(.02,len(x)),marker='|',s=12,c=col)
    a.axvline(0,c=G,lw=.55,ls=':');a.axhline(.5,c=G,lw=.45,ls=':');a.set(xlabel='NP − AF',ylabel='Donor ECDF',yticks=[0,.5,1])
    for i,(nm,col)in enumerate(zip(m,[TEAL,RED,BLUE])):txt(f,.085+.305*i,.91,nm,color=col,fontsize=5.6)
    d=old(4,'n',True);f=panel(p,'n',d,'Within-donor CHST3 expression in five matrix-state bins for 28 donor profiles. Each row is a donor and each column a bin. Values are log2(1 + CPM) centred on the donor mean, with rows grouped by source and ordered by the first-to-last bin difference. The small strip identifies source series.')
    m=d.pivot(index=['cohort','donor'],columns='bin',values='center');order=m.assign(delta=m[4]-m[0]).reset_index().sort_values(['cohort','delta']).set_index(['cohort','donor']).index;m=m.loc[order]
    a=layer(f,[.16,.225,.56,.64]);lim=max(abs(m.min().min()),abs(m.max().max()));im=cells(a,m,list(range(1,6)),None,(-lim,lim));a.set_xlabel('Matrix-state bin');a.set_ylabel('28 donors')
    cohort=m.index.get_level_values(0);g=layer(f,[.123,.225,.022,.64]);g.imshow(np.array([mpl.colors.to_rgb(PALETTE[list(dict.fromkeys(cohort)).index(z)])for z in cohort])[:,None,:],aspect='auto',interpolation='nearest');bare(g)
    for j,k in enumerate(cohort.unique()):txt(f,.74,.76-.16*j,k.replace('GSE','G').replace('PRJCA','P').replace('CNP','C'),fontsize=5.6,color=PALETTE[j])
    norm_key(f,[.74,.21,.18,.035],-round(lim,1),round(lim,1),BAL,'Δlog₂')
    d=old(4,'m',True);f=panel(p,'m',d,'Within-donor fractions of three populations in the 16-donor atlas. Individual observations are arranged in two clinical groups. Each column represents one donor. Colour encodes percent of cells on a shared scale.');d=d.sort_values(['group','NP']);m=d[['NP','Mac.','Neut.']].T;a=layer(f,[.18,.34,.78,.48]);im=cells(a,m,None,m.index,(0,100),SEA)
    n=d.group.value_counts()[d.group.iloc[0]];a.axvline(n-.5,c='white',lw=1.6)
    for j,(group,v) in enumerate(d.groupby('group',sort=False)):txt(f,.21+.40*j,.86,group.capitalize(),fontsize=5.6)
    scalebar(f,im,[.37,.17,.36,.035],[0,100],'Cells per donor (%)')

