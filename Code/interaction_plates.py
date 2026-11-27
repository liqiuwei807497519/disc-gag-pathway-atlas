from atlas_forms import *

def engineered(p):
    from glycome_ring import draw
    from assay_portraits import family
    draw(p);family(p)
    d=old(7,'h');v=t('CHO full matrix');tot=v[v.analyte.eq('Total')].pivot(index='genotype',columns='gag_class',values='value')
    m=tot.loc[d.index,['CS_DS','HS']];f=panel(p,'h',m,'CS/DS and HS amounts in the ten selected CHO genotypes. The horizontal position gives the combined amount on a log10(1 + pmol) scale; vertical position gives the CS/DS fraction of that combined pool. WT is the diamond. Genotypes without both source totals are listed at right.')
    a=layer(f,[.14,.29,.59,.53]);z=m.dropna().copy();z['sum']=z.sum(axis=1);z['cs']=z.CS_DS/z['sum'];z=z[z['sum']>0]
    a.scatter(np.log10(1+z['sum']),100*z.cs,s=24,c=TEAL,ec='white',lw=.4)
    off=[(3,3),(-2,-8),(3,3),(-2,4),(2,-7),(3,3),(1,-7)]
    for j,(gene,row) in enumerate(z.iterrows()):
        x=np.log10(1+row['sum']);y=100*row.cs
        if gene=='WT':a.scatter(x,y,s=38,c=RED,marker='D',ec='white',lw=.6,zorder=3)
        dx,dy=off[j%len(off)];a.annotate(gene,(x,y),xytext=(dx,dy),textcoords='offset points',fontsize=5.6,ha='left' if dx>=0 else 'right')
    a.set(xlabel='log₁₀(1 + total pmol)',ylabel='CS/DS share (%)');a.margins(x=.22,y=.3)
    bad=m.index[m.isna().any(axis=1)];txt(f,.77,.78,'Incomplete',color=G);txt(f,.77,.64,'\n'.join(bad),fontsize=5.6,va='top',color=G)
    d=t('Koike product comparisons');fields=['mono6S_pct_change_vs_mock','mono4S_pct_change_vs_mock','total_CS_pct_change_vs_mock','ratio_of_mean_amounts_pct_change_vs_mock'];q=d.set_index('condition').loc[['FAM20C KD','C6ST-1 OE#1','C6ST-1 OE#2'],fields]
    f=panel(p,'d',q,'Percentage changes in mono-6S, mono-4S, total CS and the 6S:4S ratio across FAM20C knockdown and C6ST-1 overexpression conditions. Each disc is centred on its assay and product, area encodes absolute change and warm or cool colour encodes gain or loss. Percentages are relative to the corresponding mock control.')
    a=layer(f,[.33,.29,.58,.52]);m=q.T;mx=np.abs(m.to_numpy()).max()
    for i in range(len(m)):
        for j in range(len(q)):
            x=m.iloc[i,j];a.scatter(j,i,s=135*abs(x)/mx+2,c=RED if x>0 else BLUE,marker='o' if x>0 else 's',ec='white',lw=.4)
    a.set(xlim=(-.53,len(q)-.48),ylim=(3.48,-.48),yticks=range(4),yticklabels=['6S','4S','CS','6S:4S'],xticks=range(len(q)),xticklabels=[x.replace('FAM20C ','').replace('C6ST-1 ','')for x in q.index]);a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=5.6);txt(f,.13,.10,'■ Loss',color=BLUE);txt(f,.54,.10,'● Gain',color=RED);txt(f,.16,.88,f'Area · max {mx:.0f}%',fontsize=5.6)
    m=old(7,'n',True);dat=ext('polymerase complementation');f=panel(p,'n',m,'Construct-by-construct cellular rescue in CHSY1/CHSY3 double-knockout cells. Each cell shows the mean CS response relative to WT for the corresponding construct. The three small dots in each cell encode the three source experiments with the same colour scale. Full construct names are listed in the source table.')
    a=layer(f,[.14,.32,.80,.43]);a.set(xlim=(-.5,6.5),ylim=(1.5,-.5));norm=mpl.colors.Normalize(0,100)
    import ast
    for i,(family,qq) in enumerate(m.groupby('family',sort=True)):
        for row in qq.itertuples():
            j=row.order;vv=ast.literal_eval(row.values_percent_WT)
            a.add_patch(mpl.patches.Rectangle((j-.48,i-.45),.96,.90,fc=SEA(norm(row.mean_percent_WT)),ec='white',lw=.3))
            for idx,raw in enumerate(vv):a.scatter(j+(idx-1)*.23,i+.13,s=10,fc=SEA(norm(raw)),ec='white',lw=.5)
    a.set_xticks(range(7),['WT','dKO','WT rescue','Site 1','Site 2','Site 3','Site 4'],rotation=20,ha='right',rotation_mode='anchor',fontsize=5.7);a.set_yticks([0,1],['CHSY1','CHSY3'],fontsize=6);a.spines[:].set_visible(False);a.tick_params(length=0)
    norm_key(f,[.42,.13,.32,.028],0,100,SEA,None);txt(f,.78,.12,'% WT',fontsize=5.6)
    m=old(7,'l');q=v[(v.gag_class=='CS_DS')&(v.analyte.isin(['D0a0','D0a4','D0a6']))&v.genotype.isin(m.index)]
    f=panel(p,'l',q,'Quantified unsulfated, 4S and 6S disaccharide amounts for the selected CHO genotypes. Circle area is proportional to pmol across all three columns. Crosses mark source entries without a numerical value.')
    a=layer(f,[.31,.22,.63,.63]);mx=q.value.max()
    for i,gen in enumerate(m.index):
        for j,k in enumerate(['D0a0','D0a4','D0a6']):
            vv=q.loc[(q.genotype==gen)&(q.analyte==k),'value'];x=vv.iat[0] if len(vv) else np.nan
            if pd.notna(x):a.scatter(j,i,s=200*x/mx if x>0 else 4,fc=[G,RED,TEAL][j] if x>0 else 'white',ec=[G,RED,TEAL][j],lw=.55)
            else:a.scatter(j,i,marker='x',c=G,s=12,lw=.6)
    a.set(xlim=(-.55,2.55),ylim=(len(m)-.4,-.6),xticks=[0,1,2],xticklabels=['0S','4S','6S'],yticks=range(len(m)),yticklabels=m.index);a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=5.6);txt(f,.37,.077,f'Area · max {mx:g} pmol',fontsize=5.8)

def loading(p):
    v=t('STRING force coordinates').copy();e=t('Rat STRING network');genes=list(v.sort_values(['module','degree','gene']).gene)
    screen=t('Rat screen').copy()
    screen['node']=screen.rat_symbol.fillna('').str.upper()
    node_rows=screen[screen.node.isin([g.upper() for g in genes])].set_index('node')
    assert node_rows.index.is_unique and len(node_rows)==len(genes)
    effects=node_rows.logFC
    e=e.copy()
    for side in ['A','B']:
        matched=e['preferredName_'+side].str.upper()
        e['accession_'+side]=matched.map(node_rows.accession)
        e['load_log2FC_'+side]=matched.map(effects)
        assert e['load_log2FC_'+side].notna().all()

    f=panel(p,'c',e.merge(v[['gene','module']],left_on='preferredName_A',right_on='gene'),
        'Rat STRING functional associations for 13 measured proteins. Nodes are ordered by source module around the ring. Node size reflects degree, node colour gives the protein-group limma log2 load-minus-control contrast from the full screen, and edge thickness increases with the combined STRING score. All 36 recorded edges are shown.')
    a=layer(f,[.08,.13,.84,.76]);bare(a);a.set(xlim=(-1.61,1.61),ylim=(-1.43,1.43));th=np.linspace(np.pi/2,np.pi/2+2*np.pi,len(genes),endpoint=False);pos={g:(np.cos(z),np.sin(z))for g,z in zip(genes,th)}
    for row in e.sort_values('score').itertuples():
        x,y=pos[row.preferredName_A];xx,yy=pos[row.preferredName_B];curve(a,(x,y),(.43*x,.43*y),(.43*xx,.43*yy),(xx,yy),color='#527B8D',lw=.25+1.55*row.score,alpha=.29+.34*row.score)
    gen=v.set_index('gene');lim=max(abs(effects.reindex([g.upper()for g in genes]).dropna()));norm=mpl.colors.Normalize(-lim,lim)
    for name,(x,y) in pos.items():
        effect=effects.get(name.upper(),np.nan)
        a.scatter(x,y,s=14+2.5*gen.at[name,'degree'],fc=BAL(norm(effect)) if np.isfinite(effect) else MISSING,ec=INK,lw=.45,zorder=3)
        a.text(x*1.11,y*1.13,name,fontsize=5.6,ha='center' if abs(x)<.20 else 'left' if x>0 else 'right',va='center')
    lim_label=round(lim,2);scalebar(f,mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(-lim,lim),cmap=BAL),[.24,.09,.36,.025],[-lim,lim],labels=[f'−{lim_label:g}',f'+{lim_label:g}']);txt(f,.64,.084,'Δlog₂',fontsize=5.6)
    for k,cap in [('e','Individual preparation profiles for 15 quantified precursor-supply proteins.'),('l','Individual preparation profiles of seven quantified proteoglycan cores.')]:
        genes=old(8,k).sort_values('delta').index
        q=t('Rat components');q=q[q.gene.isin(genes)&q.eligible].copy()
        v=q.pivot(index='gene',columns='sample',values='log2_median_centered_gene_mean').loc[genes]
        v=v[sorted(v,key=lambda s:('Con' not in s,s))];center=v.sub(v.iloc[:,:3].mean(axis=1),axis=0)
        f=panel(p,k,center,cap+' Colour encodes the log2 deviation from that protein’s three-control mean. Each column of the display is a protein. The first three rows are controls and the last three are preparations from the one loading event.');a=layer(f,[.14,.35,.81,.47]);lim=np.ceil(np.abs(center.to_numpy()).max()*2)/2
        im=cells(a,center.T,None,None,(-lim,lim));a.axhline(2.5,c='white',lw=1);a.set_yticks([1,4],['Ctrl','Load'],fontsize=5.6)
        idx=range(len(genes)) if k=='l' else range(0,len(genes),2);a.set_xticks(list(idx),[genes[i] for i in idx],rotation=36,ha='right',rotation_mode='anchor',fontsize=5.6)
        txt(f,.16,.87,f'Δlog₂ LFQ   −{lim:g}',color=BLUE,fontsize=5.6);txt(f,.58,.87,f'+{lim:g}',color=RED,fontsize=5.6)
    m=old(8,'n',True);f=panel(p,'n',m,'Leading-edge overlap between the two prespecified pathways. Each filled dot is one leading-edge protein in the indicated GAG-only, shared or CS/DS-only set. Both membership tracks use the same protein columns.')
    # The original table contains one entry per member with pathway flags.
    from pathlib import Path
    sets=t('Rat enrichment').set_index('name');ka='Glycosaminoglycan metabolism';kb='Chondroitin sulfate/dermatan sulfate metabolism'
    sa=set(sets.at[ka,'leadingEdge'].split(';'));sb=set(sets.at[kb,'leadingEdge'].split(';'))
    groups=[sorted(sa-sb),sorted(sa&sb),sorted(sb-sa)];order=sum(groups,[]);a=layer(f,[.19,.25,.76,.47])
    for i,group in enumerate([sa,sb]):
        for j,g in enumerate(order):a.scatter(j,i,c=(RED if g in sa&sb else BLUE if i==0 else TEAL) if g in group else '#E5EBEC',s=12,marker='s',linewidth=0)
    a.set(ylim=(1.6,-.6),xlim=(-.7,len(order)-.3),yticks=[0,1],yticklabels=['GAG','CS/DS'],xticks=[]);a.spines[:].set_visible(False);a.tick_params(length=0)
    for i,(label,grp) in enumerate(zip(['GAG only','Shared','CS/DS only'],groups)):txt(f,.15+i*.28,.83,f'{label}  {len(grp)}',color=[BLUE,RED,TEAL][i],fontsize=5.9)

def ecology(p):
    from assay_portraits import ligands
    ligands(p)
    ss=ordered_sites()
    d=t('GAG partner map');lig=['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate','Hyaluronan','Heparin']
    e=d.groupby(['gene','ligand']).interaction_type.apply(lambda s:2 if 'direct interaction'in set(s) else 1).unstack().reindex(columns=lig).fillna(0)
    order=e.assign(trio=e[lig[:3]].gt(0).sum(axis=1),breadth=e.gt(0).sum(axis=1)).sort_values(['trio','breadth'],ascending=False,kind='stable').index
    e=e.loc[order];mapping=d.drop_duplicates('gene').set_index('gene').loc[order];raw=t('Workbook Human spatial LFQ').set_index('accession')
    z=raw.loc[mapping.accession,ss.index].copy();z.index=e.index;z=z.sub(z.median(axis=1),axis=0)
    m=e.join(z).join(mapping[['young_NP_minus_OAF','older_NP_minus_OAF']]);f=panel(p,'a',m,'Experimental MatrixDB links to 34 NP-detected proteins are aligned to their regional profiles at 66 DIPPER sites. Each curve is one distinct ligand–protein pair. A solid curve denotes direct interaction and a dashed curve another experimental association. The 57 distinct pairs derive from 58 records. Heatmap entries are median-centred within protein; the two right columns show NP-minus-outer-AF contrasts by reference spine. Grey cells are unavailable.')
    a=layer(f,[.016,.125,.32,.775]);a.set(xlim=(0,1),ylim=(33.75,-.75));bare(a);names=['CS-A','DS','HS','HA','Hep.'];hues=[RED,GOLD,TEAL,BLUE,PURPLE];ypos=[1,8,15,23,31]
    for j,(l,y) in enumerate(zip(lig,ypos)):
        for i,g in enumerate(e.index):
            v=e.at[g,l]
            if v:curve(a,(.24,y),(.52,y),(.65,i),(.98,i),color=hues[j],alpha=.56 if v==2 else .60,lw=.68 if v==2 else .57,ls='-' if v==2 else (0,(1.6,1.5)))
        a.scatter(.24,y,c=hues[j],s=18,zorder=3,ec='white',lw=.5);a.text(.18,y,names[j],ha='right',va='center',fontsize=6,weight='bold',color=hues[j])
    for i,g in enumerate(e.index):
        a.scatter(.98,i,s=3,c=INK,lw=0);a.text(1.017,i,g,fontsize=5.6,ha='left',va='center',clip_on=False)
    a=layer(f,[.49,.125,.38,.775]);im=cells(a,z,None,None,(-4,4));boundaries66(a,len(z));site_strip(f,[.49,.905,.38,.016],ss)
    side=layer(f,[.90,.125,.075,.775]);cells(side,m.iloc[:,-2:],None,None,(-4,4))
    for j,lab in enumerate(['16 y','59 y']):txt(f,.52+j*.19,.94,lab,color=[BLUE,RED][j],weight='bold')
    for j,lv in enumerate(['3/4','4/5','5/S1']*2):txt(f,.49+.38*(j+.5)/6,.095,lv,ha='center',fontsize=5.6)
    txt(f,.90,.936,'NP–AF',fontsize=5.6);txt(f,.06,.073,'Solid  direct',color=TEAL,fontsize=5.6);txt(f,.06,.041,'Dashed  other',color=G,fontsize=5.6);scalebar(f,im,[.50,.064,.23,.021],[-4,0,4]);txt(f,.76,.058,'log₂ LFQ',fontsize=5.6)
    mm=old(9,'e');f=panel(p,'e',mm,'Median source LFQ for catabolic enzymes in outer AF, inner AF, transition and NP. In each row, the relative size of the four filled discs encodes absolute median LFQ intensity on a linear scale after reversing the log2 transform. Colour encodes deviation from the row’s four-zone median on the log2 scale.')
    a=layer(f,[.28,.25,.67,.66]);rel=mm.sub(mm.median(axis=1),axis=0);lim=np.nanmax(abs(rel));norm=mpl.colors.Normalize(-lim,lim);mx=np.nanmax(mm.to_numpy())
    for i,row in enumerate(mm.to_numpy()):
        for j,x in enumerate(row):
            if np.isfinite(x):a.scatter(j,i,s=160*2**(x-mx),fc=BAL(norm(rel.iloc[i,j])),ec='#69848F',lw=.4)
    a.set(xlim=(-.52,3.52),ylim=(len(mm)-.5,-.5),xticks=range(4),xticklabels=mm.columns,yticks=range(len(mm)),yticklabels=mm.index);a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=5.6);norm_key(f,[.35,.12,.36,.026],-lim,lim,BAL,None)
    aa=old(9,'l',True);f=panel(p,'l',aa,'Ligand repertoire breadth and spine-specific central enrichment. Each protein is plotted at its observed 16-year and 59-year NP-to-outer-AF contrasts. Symbol area encodes the number of recorded ligand classes. The diagonal indicates equal gradients.')
    a=layer(f,[.24,.31,.71,.54]);x=aa.young_NP_minus_OAF;y=aa.older_NP_minus_OAF;mask=x.notna()&y.notna();vv=np.r_[x[mask],y[mask]];lo,hi=np.min(vv)-.2,np.max(vv)+.2
    a.plot([lo,hi],[lo,hi],lw=.6,ls='--',c=G);a.axhline(0,c=NEUTRAL,lw=.55);a.axvline(0,c=NEUTRAL,lw=.55);a.scatter(x,y,c=aa.recorded_ligands,s=9*aa.recorded_ligands,cmap=SEA,vmin=1,vmax=5,ec=INK,lw=.4);a.set(xlim=(lo,hi),ylim=(lo,hi),xlabel='16 y · Δlog₂ LFQ',ylabel='59 y · Δlog₂ LFQ');txt(f,.27,.91,'Area · ligand classes',fontsize=5.7)

