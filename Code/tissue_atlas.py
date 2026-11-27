from atlas_ink import *
from scipy.cluster.hierarchy import linkage,dendrogram
from scipy.spatial.distance import squareform
def spatial_field(p):
    f=fresh(p,'b',True);sites=ordered_sites();runs=sites.index
    raw=t('Workbook Human spatial LFQ').set_index('accession');bg=t('Protein background contrasts')
    bg=bg.loc[bg.eligible.eq(True)].sort_values(['two_spine_effect','accession'],ascending=[False,True],kind='stable');assert len(bg)==250 and bg.accession.is_unique
    field=raw.loc[bg.accession,runs].astype(float);centered=field.sub(field.median(axis=1),axis=0)
    save('5b complete spatial background',centered)
    lf=.14;w=.74
    a=f.add_axes([lf,.515,w,.345]);im=mesh(a,centered,-3,3);boundaries66(a,len(field));k=bg.accession.tolist().index('Q7LGC8')
    a.set_yticks([0,k,249],['1','CHST3','250'],fontsize=5.65);a.get_yticklabels()[1].set_color(HOT);a.get_yticklabels()[1].set_weight('bold')
    a.set_ylabel('Protein rank',fontsize=6.05)
    a.plot([-.58],[k],marker='>',ms=2.5,color=HOT,clip_on=False)
    # Equal biological weight for each of the two independent spines defines the archived ordering.
    side=f.add_axes([lf+w+.01,.515,.073,.345]);score=bg.two_spine_effect.to_numpy();x0=np.zeros_like(score)
    side.fill_betweenx(np.arange(len(score)),x0,score,where=score>=0,color=HOT,alpha=.85,interpolate=True);side.fill_betweenx(np.arange(len(score)),x0,score,where=score<0,color=INKBLUE,alpha=.85,interpolate=True);side.axvline(0,c=G,lw=.38)
    side.set(ylim=(len(score)-.5,-.5),yticks=[],xticks=[0]);side.tick_params(labelsize=5.6,length=0,pad=.45);side.spines[:].set_visible(False)
    site_strip(f,[lf,.868,w,.025],sites)
    for j in range(6):f.text(lf+w*(j+.5)/6,.908,['L3/4','L4/5','L5/S1'][j%3],ha='center',fontsize=5.65)
    for j,(s,c) in enumerate([('16 years',B),('59 years',R)]):f.text(lf+w*(.25+.5*j),.963,s,ha='center',va='top',weight='bold',color=c,fontsize=7.1)
    focal=['CHST3','ACAN','COL2A1','HAPLN1','DCN','BGN','LUM','PRELP','COL11A1','CHPF','CALR','B3GALT6','B3GAT3','SMAD3']
    sub=raw[raw.gene.isin(focal)].set_index('gene')[runs];sub=sub.loc[sub.notna().sum(axis=1)>=24]
    corr=sub.T.corr(min_periods=12);tree=dendrogram(linkage(squareform(np.clip(1-corr.to_numpy(),0,2),checks=False),method='average',optimal_ordering=True),no_plot=True)
    sub=sub.iloc[tree['leaves']];sub=sub.sub(sub.median(axis=1),axis=0);save('5b focal matrix',sub)
    ax=f.add_axes([lf,.117,w,.307]);mesh(ax,sub,-3,3);boundaries66(ax,len(sub));cohort_ticks(ax,sub.index)
    for lbl in ax.get_yticklabels():
        if lbl.get_text()=='CHST3':lbl.set_weight('bold');lbl.set_color(HOT)
    de=f.add_axes([lf+w+.01,.117,.065,.307]);de.axis('off')
    for yy,xx in zip(tree['icoord'],tree['dcoord']):de.plot(xx,(np.array(yy)-5)/10,c=G,lw=.5)
    de.set_ylim(len(sub)-.5,-.5)
    f.text(lf,.458,'66 anatomical profiles · OAF → IAF → transition → NP within each level',fontsize=6.05,color=INKBLUE)
    f.text(.04,.046,'Centred log2 LFQ',fontsize=6.0,color=INKBLUE)
    scalebar(f,im,[.35,.062,.27,.022],[-3,0,3]);f.text(.69,.051,'Grey: unquantified',fontsize=5.65,color=G)
def partners(p):
    f=fresh(p,'a',True);sites=ordered_sites();d=t('GAG partner map');lig=['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate'];codes=['CS-A','DS','HS','HA','Hep.'];all_lig=lig+['Hyaluronan','Heparin']
    edge=d.groupby(['gene','ligand']).interaction_type.apply(lambda x:2 if 'direct interaction' in set(x) else 1)
    mat=edge.unstack().reindex(columns=all_lig).fillna(0);mat['three']=mat[lig].gt(0).sum(axis=1);mat['breadth']=mat[all_lig].gt(0).sum(axis=1)
    mat=mat.reset_index().sort_values(['three','breadth','gene'],ascending=[False,False,True]).set_index('gene');members=mat.index
    mapping=d.drop_duplicates('gene').set_index('gene').loc[members];assert d.groupby('gene').accession.nunique().max()==1
    raw=t('Workbook Human spatial LFQ').set_index('accession');v=raw.loc[mapping.accession,sites.index].copy();v.index=members;v=v.sub(v.median(axis=1),axis=0)
    assert int(mat[lig].gt(0).sum().sum())==22 and int(mat.three.gt(0).sum())==13
    save('9a five ligand records',mat[all_lig]);save('9a matched spatial profiles',v)
    f.text(.09,.956,'5 GAG ligands',color=INKBLUE,fontsize=6.3,weight='bold')
    f.text(.49,.956,'16 y',color=B,fontsize=6.6,weight='bold');f.text(.75,.956,'59 y',color=R,fontsize=6.6,weight='bold');f.text(.931,.908,'NP−OAF',ha='center',fontsize=5.65,color=INKBLUE)
    y0=.135;h=.705;a=f.add_axes([.139,y0,.23,h]);aa=f.add_axes([.395,y0,.465,h]);side=f.add_axes([.884,y0,.089,h])
    focus=mat.three.gt(0).sum();a.axhspan(-.5,focus-.5,color='#EEF4F4',zorder=-2)
    # A hollow mark is an experimental association. Empty means no pair in this retained table.
    hues=[HOT,AMBER,OCEAN,'#6C74AE','#8D79A3']
    for j,l in enumerate(all_lig):
        for i,val in enumerate(mat[l].astype(int)):
            if val:a.scatter(j,i,s=8.7,fc=hues[j] if val==2 else 'white',ec=hues[j],lw=.68,marker='o',zorder=3)
    a.set(xlim=(-.55,4.55),ylim=(len(mat)-.5,-.5),xticks=range(5),yticks=range(len(mat)))
    # The 13 three-ligand partners receive full row labels; label the rest only at reproducible rank intervals.
    ls=list(members)
    a.set_yticklabels(ls,fontsize=5.65);a.set_xticklabels(codes,fontsize=5.6,rotation=45,ha='right',rotation_mode='anchor');clean(a)
    for i,tx in enumerate(a.get_yticklabels()):
        if i<4:tx.set_color(HOT);tx.set_weight('bold')
    im=mesh(aa,v,-4,4);boundaries66(aa,len(v));site_strip(f,[.395,.85,.465,.023],sites)
    for j in range(6):f.text(.395+.465*(j+.5)/6,.883,['3/4','4/5','5/S1'][j%3],ha='center',fontsize=5.6)
    s=mapping[['young_NP_minus_OAF','older_NP_minus_OAF']];mesh(side,s,-4,4);side.set_xticks([0,1],['16','59'],fontsize=5.6);side.set_xlabel('Age (y)',fontsize=5.6,labelpad=.3)
    for ax in [a,aa,side]:ax.axhline(focus-.5,c=HOT,lw=.82)
    f.text(.035,.055,'● Direct   ○ Other experimental',fontsize=5.65,color=INKBLUE)
    scalebar(f,im,[.53,.070,.25,.018],[-4,0,4]);f.text(.52,.071,'log2 LFQ',ha='right',fontsize=5.65)
def chemical_field(p):
    f=fresh(p,'d',True);d=t('Gurr regional amounts');levels=d.level.drop_duplicates().tolist()
    af=d[d.region=='AF'].set_index('level').loc[levels];np_=d[d.region=='NP'].set_index('level').loc[levels]
    cols=['cs6_nmol_mg','cs4_nmol_mg','cs6_cs4'];ratio=np_[cols]/af[cols]
    save('6d within-level fold matrix',ratio);ii=levels.index('L2/3');v=ratio.iloc[ii]
    f.text(.09,.94,'NP / AF',fontsize=7.6,weight='bold',color=INKBLUE)
    a=f.add_axes([.19,.37,.54,.50]);im=mesh(a,np.log2(ratio),-3,3);a.set_yticks(range(len(levels)),levels,fontsize=5.65);a.set_xticks(range(3),['6S amount','4S amount','6S:4S'],fontsize=5.7)
    a.add_patch(Rectangle((-.5,ii-.50),3,1,fc='none',ec=HOT,lw=1.15,clip_on=False))
    for j in range(3):
        for i in range(len(levels)):
            r=ratio.iat[i,j]
            if np.isfinite(r):a.text(j,i,f'{r:.2f}',ha='center',va='center',fontsize=5.7,color='white' if abs(np.log2(r))>1.75 else INK,weight='bold' if i==ii else 'normal')
    f.text(.756,.73,'L2/3',color=HOT,weight='bold',fontsize=7.2)
    f.text(.754,.58,f'{v.iloc[2]:.2f}×',color=HOT,weight='bold',fontsize=12)
    f.text(.755,.50,'6S:4S',color=INKBLUE,fontsize=6.2)
    z=f.add_axes([.20,.12,.70,.125]);zs=[('Mono-6S',cols[0],C),('Mono-4S',cols[1],R)]
    for j,(g,k,c) in enumerate(zs):
        vals=[af.at['L2/3',k],np_.at['L2/3',k]];z.hlines(j,*vals,color=c,lw=1.5);z.scatter(vals[0],j,fc='white',ec=c,s=17,lw=.8);z.scatter(vals[1],j,fc=c,ec='white',s=21,lw=.3)
    z.set(yticks=[0,1],yticklabels=['6S','4S'],ylim=(1.5,-.5),xlabel='L2/3 · nmol/mg dry tissue');z.xaxis.set_major_locator(MaxNLocator(4));z.tick_params(labelsize=5.7)
    f.text(.19,.283,'○ AF    ● NP',fontsize=5.7,color=INKBLUE);scalebar(f,im,[.56,.292,.29,.013],[-3,0,3]);f.text(.54,.286,'log2 ratio',ha='right',fontsize=5.65)

