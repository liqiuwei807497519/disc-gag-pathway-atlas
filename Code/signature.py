from studio import *
from matplotlib.path import Path as Path2
from matplotlib.patches import PathPatch,Ellipse,Polygon
from scipy.cluster.hierarchy import linkage,dendrogram
from scipy.spatial.distance import squareform
from scipy.ndimage import gaussian_filter

def cell_reference(page):
    f=page.custom('a');a=f.add_axes([.025,.245,.96,.715]);v=t('Atlas A')
    keys=['NP_lineage','Neutrophils','Erythroid','Inflammatory_Macrophages','T_cells','B_cells','Endothelial','Ambiguous','Unknown']
    hues=['#2975A4','#E2A32A','#D94B65','#1B916F','#614B9C','#5BB2D4','#C36BA0','#AB93AA','#C3CDD0']
    for i in [8,7,0,1,2,3,4,5,6]:
        key,col=keys[i],hues[i]
        q=v[v.historical_operational_label==key];a.scatter(q.UMAP1,q.UMAP2,s=.85,color=col,lw=0,alpha=.85,rasterized=True)
        h,x,y=np.histogram2d(q.UMAP1,q.UMAP2,bins=32);ix,iy=np.unravel_index(gaussian_filter(h,1.4).argmax(),h.shape)
        if i<7:
            smooth=gaussian_filter(h,1.0)
            a.contour((x[:-1]+x[1:])/2,(y[:-1]+y[1:])/2,smooth.T,levels=[smooth.max()*.35],colors=[col],linewidths=.58,alpha=.95)
        # Numbered keys share order with the adjacent marker matrix.
        if key not in ['Ambiguous','Unknown']:
            a.text((x[ix]+x[ix+1])/2,(y[iy]+y[iy+1])/2,str(i+1),color='white',fontsize=6.2,ha='center',va='center',weight='bold',bbox=dict(boxstyle='circle,pad=.13',fc=col,ec='white',lw=.5))
    a.set_aspect('equal');a.axis('off')
    z=v.groupby(['group','donor','historical_operational_label']).size().unstack(fill_value=0).reindex(columns=keys,fill_value=0);frac=z.div(z.sum(axis=1),axis=0)
    track=f.add_axes([.04,.093,.92,.13]);bottom=np.zeros(len(frac))
    for key,col in zip(keys,hues):
        track.bar(np.arange(len(frac)),frac[key],bottom=bottom,color=col,width=.88,lw=0);bottom+=frac[key]
    track.set(xlim=(-.6,len(z)-.4),ylim=(0,1),xticks=[],yticks=[]);clean(track)
    f.text(.04,.014,'16 donor profiles · GSE153066 · 60,878 cells',fontsize=6.05,color=G)
    a=page.axis('b');d=t('Marker dot values');genes=['KRT19','CA12','CSF3R','FCGR3B','HBB','GYPA','LST1','FCER1G','CD3D','TRAC','MS4A1','CD79A','PECAM1','VWF']
    v=d[d.gene.isin(genes)].copy();raw=['NP lineage','Neutrophils','Erythroid','Macrophages','T cells','B cells','Endothelial','Ambiguous','Unknown']
    for i,c in enumerate(hues):a.add_patch(Rectangle((-.86,i-.40),.16,.80,color=c,lw=0))
    sc=a.scatter(v.gene.map({g:i for i,g in enumerate(genes)}),v.label.map({g:i for i,g in enumerate(keys)}),s=.78*v.percent_positive,c=v.mean_log1p_cp10k,cmap=SEQ,lw=.27,ec='#495F65',zorder=3)
    for i,col in enumerate(hues[:7]):
        a.add_patch(Rectangle((2*i-.45,-.77),1.9,.16,fc=col,lw=0))
        if i:a.axvline(2*i-.5,c='#DDE4E4',lw=.5,zorder=-1)
    a.set(yticks=range(9),yticklabels=[f'{i+1}  {k}' for i,k in enumerate(raw)],xticks=range(len(genes)),xticklabels=genes,xlim=(-.9,len(genes)-.45),ylim=(8.55,-.83))
    a.tick_params(axis='x',rotation=60,labelsize=5.8);a.tick_params(axis='y',labelsize=6,pad=.6);clean(a)
    bar=a.figure.colorbar(sc,ax=a,orientation='horizontal',fraction=.055,aspect=32,shrink=.53,pad=.055);bar.set_label('Mean log expression',fontsize=6,labelpad=0);bar.ax.tick_params(labelsize=5.5)
    hs=[Line2D([],[],ls='',marker='o',ms=np.sqrt(.78*v),mfc='white',mec=G,mew=.45,label=f'{v}%') for v in [10,50,90]]
    a.legend(handles=hs,loc='lower center',bbox_to_anchor=(.50,1.01),ncol=3,fontsize=5.75,handletextpad=.14,columnspacing=.7,borderpad=.05)
def gagome(page):
    f=page.custom('c');d=t('CHO full matrix');gens=list(d.genotype.drop_duplicates())
    analytes=list(d[['gag_class','analyte']].drop_duplicates().itertuples(index=False,name=None))
    assert len(gens)==41 and len(analytes)==17
    mat=d.pivot(index=['gag_class','analyte'],columns='genotype',values='value').reindex(index=pd.MultiIndex.from_tuples(analytes),columns=gens)
    a=f.add_axes([.09,.315,.89,.535]);q=np.log10(1+mat);pal=SEQ.copy();pal.set_bad('#DFE1E4');im=a.imshow(q,aspect='auto',interpolation='nearest',vmin=0,vmax=np.ceil(q.max().max()),cmap=pal)
    a.set_yticks(range(len(mat)),[x[1] if x[1]!='Total' else ('Σ CS/DS' if x[0]=='CS_DS' else 'Σ HS') for x in analytes],fontsize=5.4);clean(a);a.tick_params(axis='y',pad=.5)
    # Align the focal intervention labels to their columns; full 41 genotype names are in the figure source.
    show=['WT','Xylt2','B3galt6','B3gat3','Fam20b','Chsy1','Chpf2','Extl3','Ext1','Dse','Chst11','Chst14','Ndst1','Hs2st1','Chst3 KI','Chst15 KI']
    inds=np.arange(len(gens));a.set_xticks(inds,gens,rotation=72,ha='right',rotation_mode='anchor',fontsize=5.65)
    cs=analytes.index(('CS_DS','D0a6'));ki=gens.index('Chst3 KI')
    a.add_patch(Rectangle((ki-.5,cs-.5),1,1,fill=False,ec='#C92652',lw=1.3))
    a.axhline(sum(x[0]=='CS_DS' for x in analytes)-.5,color='white',lw=2)
    f.text(.091,.88,'41 cell genotypes',fontweight='bold',fontsize=7,color=INK)
    f.text(.42,.88,'Chst3 knock-in  ·  mono-6S = 47.1 pmol (67.6% of CS/DS)',fontsize=6.5,color=R)
    strip=f.add_axes([.09,.855,.89,.020]);strip.set(xlim=(-.5,40.5),ylim=(0,1));strip.axis('off')
    for l,h,co in [(0,1,G),(1,7,Y),(7,12,C),(12,19,B),(19,27,P),(27,33,'#648C8A'),(33,41,R)]:
        strip.add_patch(Rectangle((l-.5,0),h-l,1,fc=co,ec='white',lw=.45))
    bar=f.colorbar(im,cax=f.add_axes([.65,.052,.25,.023]),orientation='horizontal');bar.ax.tick_params(labelsize=5.5,pad=0,length=1);f.text(.64,.058,'log10(1 + pmol)',ha='right',va='center',fontsize=6)
def pressure_matrix(page):
    f=page.custom('a');d=t('Rat components').query('eligible==True');cols=sorted(d['sample'].unique(),key=lambda x:('Con' not in x,x))
    m=d.pivot(index='gene',columns='sample',values='log2_median_centered_gene_mean')[cols].dropna();z=m.sub(m.mean(axis=1),axis=0).div(m.std(axis=1),axis=0)
    tr=dendrogram(linkage(z,'average',metric='correlation',optimal_ordering=True),no_plot=True);z=z.iloc[tr['leaves']]
    assert len(z)==61
    a=f.add_axes([.18,.12,.51,.71]);im=a.imshow(z,cmap=DIV,vmin=-2,vmax=2,aspect='auto',interpolation='nearest');clean(a);a.axvline(2.5,c='white',lw=1.2)
    labs=['B3GALT6','B3GAT3','COL2A1','B4GALT7','XYLT2','HSPG2','CHST11','CANX','BGN','HAPLN1','PAPSS2','CHPF'];idx=[i for i,x in enumerate(z.index) if x in labs];a.set_yticks(idx,[z.index[i] for i in idx],fontsize=6);a.yaxis.tick_right();a.set_xticks(range(6),['C1','C2','C3','L1','L2','L3'],fontsize=5.8);a.tick_params(pad=1)
    den=f.add_axes([.035,.12,.105,.71]);den.axis('off')
    for ys,xs in zip(tr['icoord'],tr['dcoord']):den.plot(xs,(np.array(ys)-5)/10,c=G,lw=.5)
    den.set(ylim=(len(z)-.5,-.5),xlim=(max(max(x) for x in tr['dcoord']),0))
    src=d.drop_duplicates('gene').set_index('gene').loc[z.index]
    cat=[]
    for g in src.itertuples():
        cat.append({'L':Y,'C':C,'P':B}.get(g.set_id,P if 'transport' in g.primary_step or 'supply' in g.primary_step else '#7B909E'))
    st=f.add_axes([.149,.12,.021,.71]);st.imshow(np.array([mpl.colors.to_rgb(c) for c in cat])[:,None,:],aspect='auto',interpolation='nearest');st.axis('off')
    f.text(.17,.882,'Control',fontsize=6.1,color=G);f.text(.465,.882,'200 kPa',fontsize=6.1,color=R);f.text(.17,.851,'3 preparations',fontsize=5.65);f.text(.465,.851,'1 loading event',fontsize=5.65)
    for j,(tag,col) in enumerate([('Linker',Y),('Chain',C),('Folding',B),('Supply',P),('Matrix',G)]):
        f.text(.029+j*.192,.035,tag,fontsize=5.55,color=col,weight='bold')
    bar=f.colorbar(im,cax=f.add_axes([.21,.066,.39,.012]),orientation='horizontal',ticks=[-2,0,2]);bar.ax.tick_params(labelsize=5.4,pad=.2,length=.5);f.text(.62,.071,'Row z',va='center',fontsize=5.8)
def network(page):
    f=page.custom('c');a=f.add_axes([.29,.17,.68,.67]);edges=t('Rat STRING network');rat=t('Rat screen').set_index('rat_symbol')
    names=sorted(set(edges.preferredName_A)|set(edges.preferredName_B),key=lambda n:(-sum((edges.preferredName_A==n)|(edges.preferredName_B==n)),n))
    m=pd.DataFrame(np.nan,index=names,columns=names)
    for x in edges.itertuples():m.loc[x.preferredName_A,x.preferredName_B]=m.loc[x.preferredName_B,x.preferredName_A]=x.score
    assert np.isfinite(m.to_numpy()).sum()==72
    im=a.imshow(np.ma.masked_invalid(m),vmin=.4,vmax=1,cmap=SEQ.with_extremes(bad='#EFF1F1'),interpolation='nearest',aspect='auto');clean(a)
    a.set_yticks(range(13),[f'{i+1} {n}' for i,n in enumerate(names)],fontsize=5.6);a.set_xticks(range(0,13,2),range(1,14,2),fontsize=5.6);a.tick_params(pad=.2)
    for i,n in enumerate(names):a.add_patch(Rectangle((i-.45,i-.45),.90,.90,fc=DIV(Normalize(-1.05,1.05)(rat.at[n,'logFC'])),lw=0))
    f.text(.05,.874,'13 proteins · 36 STRING edges',fontsize=6.2,color=INK)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=Normalize(.4,1),cmap=SEQ),cax=f.add_axes([.16,.055,.31,.016]),orientation='horizontal',ticks=[.4,1]);cb.ax.tick_params(labelsize=5.6,pad=.2,length=.6)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=Normalize(-1.05,1.05),cmap=DIV),cax=f.add_axes([.62,.055,.31,.016]),orientation='horizontal',ticks=[-1,1]);cb.ax.tick_params(labelsize=5.6,pad=.2,length=.6)
    f.text(.16,.078,'Edge score',fontsize=5.6,color=G);f.text(.62,.078,'Diagonal · log2',fontsize=5.6,color=G)
def partner_map(page):
    f=page.custom('a');a=f.add_axes([.025,.075,.94,.77]);a.set(xlim=(0,1),ylim=(-.8,13.8));a.axis('off')
    ligs=['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate'];labels=['CS-A','DS','HS'];hues=[R,Y,C]
    src=t('GAG partner map');q=src[src.ligand.isin(ligs)];edges=q.groupby(['ligand','gene']).interaction_type.apply(lambda x:'direct interaction' in set(x));names=sorted(q.gene.unique(),key=lambda k:(-sum(i[1]==k for i in edges.index),k))
    assert len(names)==13 and len(edges)==22
    vals=q.drop_duplicates('gene').set_index('gene');norm=Normalize(-4,4);dest={name:12-i for i,name in enumerate(names)}
    for j,(l,lab,c) in enumerate(zip(ligs,labels,hues)):
        keys=[k for k in names if (l,k)in edges.index];start=[10.8,7.05,2.6][j];offset=(np.arange(len(keys))-(len(keys)-1)/2)*.20
        a.plot([.13,.13],[start+offset.min()-.18,start+offset.max()+.18],color=c,lw=5.3,solid_capstyle='butt')
        a.text(.115,start,lab,va='center',ha='right',weight='bold',fontsize=7.5,color=c)
        for k,dy in zip(keys,offset):
            y=dest[k]+(.14*(j-1));path=Path2([(.135,start+dy),(.33,start+dy),(.40,y),(.59,y)],[1,4,4,4]);a.add_patch(PathPatch(path,fc='none',ec=c,lw=.99,alpha=.88,ls='-' if edges[l,k] else (0,(2.0,1.9))))
    for i,name in enumerate(names):
        y=dest[name];a.plot([.59,.61],[y,y],c=INK,lw=.7);a.text(.625,y,name,va='center',fontsize=6.25,weight='bold' if i<4 else 'normal')
        for x,g in [(.845,'young_NP_minus_OAF'),(.923,'older_NP_minus_OAF')]:
            val=vals.at[name,g];a.add_patch(Rectangle((x,y-.402),.062,.804,fc=DIV(norm(val)) if np.isfinite(val) else '#DCDFE2',ec='white' if np.isfinite(val)else G,lw=.27,hatch=None if np.isfinite(val) else '///'))
    a.text(.876,13,'16 y',ha='center',weight='bold',fontsize=6.1);a.text(.953,13,'59 y',ha='center',weight='bold',fontsize=6.1)
    f.text(.047,.868,'Experimental ligand records',fontsize=6.3,color=G);f.text(.74,.868,'NP − outer AF',fontsize=6.3,color=G)
    f.text(.035,.021,'Solid: direct    Dashed: other experimental',fontsize=6,color=G)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=DIV),cax=f.add_axes([.695,.051,.24,.014]),orientation='horizontal',ticks=[-4,0,4]);cb.ax.tick_params(labelsize=5.5,length=1,pad=.5)

