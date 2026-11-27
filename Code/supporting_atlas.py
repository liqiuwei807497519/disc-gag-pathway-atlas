from atlas_ink import *
def background(p):
    f=p.tiles['e'][0];a,h=f.axes[:2];a.set_position([.15,.33,.79,.32]);h.set_position([.15,.14,.79,.13])
    d=t('Protein background contrasts');d=d[d.eligible.eq(True)].sort_values('two_spine_effect',ascending=False,kind='stable').set_index('accession')
    cols=[k+' '+l for k in ['young','aged'] for l in ['L3/4','L4/5','L5/S1']]
    q=d[cols].T;assert q.shape==(6,250);save('S1e six-level reference field',q)
    v=f.add_axes([.15,.728,.79,.185]);mesh(v,q,-3,3,cmap=BAL);v.set_yticks([1,4],['16 y','59 y']);v.axhline(2.5,c='white',lw=.7)
    i=q.columns.get_loc('Q7LGC8');v.axvline(i,c=HOT,lw=.85);f.text(.15+.79*(i+.5)/250,.930,'CHST3',ha='center',fontsize=6.0,color=HOT,weight='bold');f.text(.17,.675,'Level contrasts · NP − outer AF · log2',fontsize=5.75,color=INKBLUE)
    scalebar(f,mpl.cm.ScalarMappable(norm=Normalize(-3,3),cmap=BAL),[.67,.681,.22,.012],[-3,0,3])
def influence(p):
    f=fresh(p,'c',True);d=t('Donor deletions').query("target=='ACAN'");v=t('Donor verification').query("target=='ACAN'").set_index('cohort')
    co=v.index.tolist();m=np.full((len(co),max(int(i)for i in v.n)),np.nan);e=[]
    for i,n in enumerate(co):
        q=d[d.cohort.eq(n)].sort_values('omitted_donor',kind='stable');m[i,:len(q)]=q.rho.to_numpy()-v.at[n,'rho'];e.extend([{'cohort':n,'column':k+1,'donor':rr.omitted_donor,'rho_full':v.at[n,'rho'],'rho_omit':rr.rho}for k,rr in enumerate(q.itertuples())])
    save('S2c omitted donor ranks',pd.DataFrame(e));a=f.add_axes([.22,.47,.74,.39]);lim=max(.1,np.ceil(np.nanmax(abs(m))*10)/10);im=mesh(a,m,-lim,lim);a.set_yticks(range(len(co)),[k.replace('GSE','G')for k in co],fontsize=5.65);a.set_xticks([0,4,9,14,17],['1','5','10','15','18'],fontsize=5.6)
    f.text(.22,.905,'One omitted donor per column within each cohort',fontsize=6.0,color=INKBLUE)
    scalebar(f,im,[.63,.383,.27,.015],[-lim,0,lim]);f.text(.61,.384,'Δρ from full cohort',fontsize=5.6,ha='right')
    a=f.add_axes([.21,.125,.71,.18])
    for j,n in enumerate(co):
        row=v.loc[n]
        if not np.isfinite(row.rho):a.text(j,0,'NE',ha='center',fontsize=5.6,color=G);continue
        a.vlines(j,row.LOO_min,row.LOO_max,color=OCEAN,lw=1.1);a.scatter(j,row.rho,c=HOT,marker='D',s=16,ec='white',lw=.3,zorder=3)
    a.axhline(0,c=G,lw=.5,ls=':');a.set_xticks(range(len(co)),[s.replace('GSE','G').replace('PRJCA','P').replace('CNP','C')for s in co],rotation=35,ha='right',rotation_mode='anchor',fontsize=5.6);a.set_ylabel('CHST3–ACAN ρ',fontsize=5.7)
def recovery(p):
    f=p.tiles['a'][0];a=f.axes[0];d=t('H7 acceptor means');wt=d[d.group.eq('H7-WT')].set_index('readout')['mean']
    groups=['H7-WT','H7-Y182C','H7-D207H','H7-G217S','H7-GlcAT-I','H7-Mock'];reads=['cell_lysate_B3GALT6_activity','endogenous_GAG','4MUX_nominal_lower','4MUX_nominal_higher','cotransfected_decorin_His']
    save('S3a assay ranges',d.assign(min_percent=100*d['min']/d.readout.map(wt),max_percent=100*d['max']/d.readout.map(wt),median_percent=100*d['median']/d.readout.map(wt)))
    for row in d.itertuples():
        if row.readout not in reads or row.group not in groups or pd.isna(row.mean):continue
        i,j=groups.index(row.group),reads.index(row.readout);scale=.82/220;offset=j-.41
        lo,hi,med=[100*x/wt[row.readout] for x in [row.min,row.max,row.median]]
        color='white'if row.WT_relative_mean_pct>71 else INKBLUE
        a.hlines(i+.29,offset+lo*scale,offset+hi*scale,color=color,lw=1.0)
        a.scatter(offset+med*scale,i+.29,s=5,marker='D',c=color,lw=0,zorder=4)
    f.text(.55,.369,'Cell marks: source range and median (0–220% of assay WT)',ha='center',fontsize=5.65,color=G)
def genotype(p):
    f=fresh(p,'a',True);d=t('CHO full matrix');gs=list(d.genotype.drop_duplicates());an=list(d[['gag_class','analyte']].drop_duplicates().itertuples(index=False,name=None));dd=d.set_index(['gag_class','analyte','genotype'])
    mat=dd.percent_WT.unstack('genotype').reindex(index=pd.MultiIndex.from_tuples(an),columns=gs);q=np.log2(mat.where(mat>0)/100)
    a=f.add_axes([.155,.38,.825,.485]);im=mesh(a,q,-3,3);cohort_ticks(a,[('CS 'if cl=='CS_DS'else'HS ')+s for cl,s in an]);a.set_xticks([]);a.axhline(7.5,c='white',lw=1.0)
    for r in d[d.ratio_status.eq('WT dash')].itertuples():a.scatter(gs.index(r.genotype),an.index((r.gag_class,r.analyte)),marker='x',c=INKBLUE,s=6,lw=.7)
    cs=d[d.analyte.eq('Total')].pivot(index='gag_class',columns='genotype',values='value').reindex(index=['CS_DS','HS'],columns=gs);save('S4a reference and class totals',cs)
    b=f.add_axes([.155,.29,.825,.054]);z=np.log10(1+cs);im2=mesh(b,z,0,3,cmap=SEA);cohort_ticks(b,['CS/DS','HS']);b.set_xticks(range(len(gs)),gs,rotation=85,ha='right',rotation_mode='anchor',fontsize=5.6)
    for ax in [a,b]:ax.axvline(gs.index('Chst3 KI')-.5,color=HOT,lw=.7);ax.axvline(gs.index('Chst3 KI')+.5,color=HOT,lw=.7)
    f.text(.16,.925,'41 genotypes × 17 analytes / totals',weight='bold',fontsize=6.6,color=INKBLUE);f.text(.16,.353,'Absolute class totals',fontsize=5.7,color=INKBLUE)
    scalebar(f,im,[.17,.115,.28,.013],[-3,0,3],'log2(genotype / WT)');scalebar(f,im2,[.66,.115,.26,.013],[0,1,2,3],'log10(1 + pmol)')
def spatial_support(p):
    f=p.tiles['c'][0];axes=list(f.axes);old=axes[0];old.set_position([.14,.525,.83,.32])
    # Use the same within-level run order as the LFQ matrix above.
    d=t('DIPPER six spatial entries');gs=['B3GALT6','B3GAT3','CHST3','SMAD3','PAPSS1','PAPSS2'];md=d[d.gene.eq('CHST3')].copy();md['zord']=md.zone.map({'NP':0,'NP/IAF':1,'IAF':2,'OAF':3});md=md.sort_values(['donor','level','zord','run'])
    m=d.pivot(index='gene',columns='run',values='n_direct_unique').loc[gs,md.run];save('S5c direct sequence field',m)
    a=f.add_axes([.14,.382,.83,.087]);v=np.log10(1+m);hi=max(1,np.ceil(v.max().max()));im=mesh(a,v,0,hi,cmap=SEA);a.set_yticks([0,2,5],['B3GALT6','CHST3','PAPSS2'],fontsize=5.6);boundaries66(a,6)
    for tx in f.texts:
        if tx.get_text()=='Deposited log2 LFQ':tx.set_position((.145,.332));tx.set_ha('left')
    axes[1].set_position([.32,.337,.15,.012])
    f.text(.52,.332,'log10(1 + peptides)',fontsize=5.65,color=INKBLUE)
    scalebar(f,im,[.74,.337,.15,.012],[0,hi])
    axes[2].set_position([.15,.097,.80,.15]);axes[2].legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=5.55,borderpad=.05)
def reporter(p):
    data=t('MPRA ledger');cell=['A549','HEPG2','K562','SKNSH','HCT116'];assert len(data)==800 and data.v.nunique()==160
    key=data[['v','cs_specific_prob']].drop_duplicates().sort_values(['cs_specific_prob','v'],ascending=[False,True]);order=key.v.to_list()
    d=data.assign(state=np.where(~data.measured,0,np.where(data.source_emVar.eq(True),2,1)))
    m=d.pivot(index='v',columns='cell_type',values='state').reindex(index=order,columns=cell);save('S6d reporter states',m)
    f=fresh(p,'d',True);a=f.add_axes([.20,.24,.72,.57]);cm=ListedColormap(['#EBEEEE','#75A7AA',HOT]);mesh(a,m,0,2,cmap=cm);a.set_xticks(range(5),cell,rotation=45,ha='right',rotation_mode='anchor',fontsize=5.65);a.set_yticks([0,79,159],['1','80','160'],fontsize=5.65);a.set_ylabel('Variant rank',fontsize=5.65)
    f.text(.19,.90,'652 measured',fontsize=6.25,color=OCEAN,weight='bold');f.text(.19,.845,'20 emVar calls',fontsize=6.15,color=HOT,weight='bold')
    f.text(.18,.055,'Grey: unmeasured',fontsize=5.65,color=G)
    # Sequence-level annotation mass within each of the fifteen nominated genes.
    f=p.tiles['a'][0];a=f.axes[0];tu=t('FG tuples');nom=t('FG nominations').sort_values('union_component_mass');save('S6a variant annotations',tu)
    for j,row in enumerate(nom.itertuples()):
        g=tu[(tu.source_cs_id==row.source_cs_id)&(tu.gene_id==row.gene_id)]
        start=0.
        for cat in [(True,False),(False,True),(True,True)]:
            vv=g[g.contact_positive.eq(cat[0])&g.model_positive.eq(cat[1])].sort_values('position')
            for mass in vv.component_probability:
                start+=float(mass);a.vlines(start,j-.34,j+.34,color='white',lw=.43)
def peptide(p):
    f=p.tiles['e'][0];a=f.axes[0];a.set_position([.22,.13,.70,.40])
    for tx in f.texts:
        if tx.get_text()in ['○ Raw','◆ Background-centred']:tx.set_position((tx.get_position()[0],.556))
    d=t('Direct peptide level checks');order=[(s,l)for s in ['young','aged']for l in ['L3/4','L4/5','L5/S1']]
    m=d.pivot(index='min_sequences',columns=['spine','level'],values='relative_log2_ratio').reindex(columns=pd.MultiIndex.from_tuples(order));save('S7e peptide thresholds',m)
    z=f.add_axes([.22,.70,.70,.175]);im=mesh(z,m,-2.5,2.5);cohort_ticks(z,[str(v) for v in m.index]);z.set_xticks(range(6),['3/4','4/5','5/S1']*2,fontsize=5.6);z.axvline(2.5,c='white',lw=1);z.set_ylabel('Min. peptides',fontsize=5.6)
    f.text(.32,.91,'16 y',color=B,fontsize=6);f.text(.73,.91,'59 y',color=R,fontsize=6)
    for j in range(6):
        for i in range(3):
            v=m.iat[i,j]
            if np.isfinite(v):z.text(j,i,f'{v:.1f}',ha='center',va='center',fontsize=5.6,color='white' if abs(v)>1.5 else INK)
def supporting(p):
    fn={'S1':background,'S2':influence,'S3':recovery,'S4':genotype,'S5':spatial_support,'S6':reporter,'S7':peptide}
    fn[p.n](p)

