from atlas_ink import *
from matplotlib.patches import Polygon
from matplotlib.colors import LinearSegmentedColormap
from scipy.stats import t as student
def genomic(p):
    f=fresh(p,'c',True)
    D=t('Disease locus');Q=t('Synovium locus').copy();Q['v']=Q.variant_id.str.replace(r'^chr','',regex=True).str.split('_').str[:4].str.join(':')
    ld=t('FIN locus LD')[['v','dosage_r2']];colours=['#D1DDE0','#8DC6C4','#3294A3','#4F5998',HOT];cm=ListedColormap(colours);bounds=BoundaryNorm([0,.2,.4,.6,.8,1.00001],5)
    bounds_x=(71.935,72.055)
    alleles=[('10:71991935:G:GA','G>GA','^',AMBER),('10:72009234:C:A','rs4148941','D',HOT)]
    for i,(tab,k,pv,lab,y0,h) in enumerate([(D,'position','p','FinnGen',.715,.188),(Q,'pos','pval_nominal','Synovium',.492,.168)]):
        a=f.add_axes([.135,y0,.83,h]);v=tab.merge(ld,how='left',on='v',validate='many_to_one');v=v[v[k].between(bounds_x[0]*1e6,bounds_x[1]*1e6)]
        missing=v.dosage_r2.isna()
        a.scatter(v.loc[missing,k]/1e6,-np.log10(v.loc[missing,pv]),s=3,c='#CAD1D5',lw=0);a.scatter(v.loc[~missing,k]/1e6,-np.log10(v.loc[~missing,pv]),s=5,c=v.loc[~missing,'dosage_r2'],cmap=cm,norm=bounds,lw=0)
        for allele,name,mk,co in alleles:
            item=v[v.v==allele]
            if not len(item):continue
            xp=item.iloc[0][k]/1e6;yp=-np.log10(item.iloc[0][pv]);a.axvline(xp,c=co,lw=.6,ls=':');a.scatter(xp,yp,s=32,marker=mk,fc=co,ec='white',lw=.47,zorder=4)
            if i==0:a.annotate(name,(xp,yp),xytext=((-6,-8) if mk=='^' else (5,-9)),textcoords='offset points',ha='right'if mk=='^'else'left',color=co,fontsize=5.8,weight='bold')
        a.set(xlim=bounds_x,ylabel=lab+'\n−log10 P');a.tick_params(axis='x',labelbottom=False,length=0);a.yaxis.set_major_locator(MaxNLocator(3))
    scalebar(f,mpl.cm.ScalarMappable(norm=bounds,cmap=cm),[.60,.95,.30,.015],[0,.4,.8,1],labels=['0','.4','.8','1']);f.text(.575,.951,'FIN r² · rs4148941',ha='right',fontsize=5.7)
    gene=json.loads((SRC/'CHST3 annotation.json').read_text('utf8'))['transcript'];a=f.add_axes([.135,.397,.83,.06])
    a.hlines(.5,gene['start']/1e6,gene['end']/1e6,color=INKBLUE,lw=.65)
    for e in gene['Exon']:a.add_patch(Rectangle((e['start']/1e6,.29),max(e['end']-e['start'],1)/1e6,.42,fc=OCEAN,lw=0))
    for e in gene['UTR']:
        if e['type']=='three_prime_utr':a.add_patch(Rectangle((e['start']/1e6,.34),(e['end']-e['start'])/1e6,.32,fc=HOT,lw=0))
    a.set(xlim=bounds_x,ylim=(0,1),yticks=[],xticks=[71.94,71.98,72.02,72.05]);a.tick_params(axis='x',labelsize=5.6,length=1,pad=.25);a.spines['left'].set_visible(False)
    f.text(.13,.337,'Chr10 (Mb) · CHST3 →',fontsize=5.7,color=INKBLUE)
    members=t('FG members');m=members.loc[members.region.eq('chr10:70500036-73500036'),'v'].unique()
    requested=set(m)|{u for u,_,_,_ in alleles}|{'10:72000036:T:C'}
    # Include a reproducible backbone of common, fully called markers across the displayed interval.
    with np.load(SRC/'FIN reference dosages.npz',allow_pickle=False) as z:
        keys=list(map(str,z['keys']));pos=np.array([int(k.split(':')[1]) for k in keys]);gg=z['dosages']
        af=gg.mean(axis=1)/2;maf=np.minimum(af,1-af)
        valid=(gg.min(axis=1)>=0)&(gg.max(axis=1)<=2)&(maf>=.05)&(pos>=71935000)&(pos<=72055000)
        by_bin={}
        for j in np.flatnonzero(valid):
            region=(pos[j]-71935000)//2500;mid=71935000+(region+.5)*2500
            candidate=(abs(pos[j]-mid),keys[j])
            if region not in by_bin or candidate<by_bin[region]:by_bin[region]=candidate
        union=requested|{v[1] for v in by_bin.values()};ids=sorted(union,key=lambda k:(int(k.split(':')[1]),k))
        selection=pd.DataFrame({'variant':ids,'source_credible_or_focal':[k in requested for k in ids],'reference_bin_representative':[k in {v[1]for v in by_bin.values()}for k in ids]})
        save('3c reference marker selection',selection.set_index('variant'))
        g=gg[[keys.index(k)for k in ids]].astype(float)
    assert len(requested)==36 and g.shape[1]==99 and g.shape[0]>65 and np.isin(g,[0,1,2]).all() and (g.std(axis=1)>0).all()
    r2=np.corrcoef(g)**2;save('3c pairwise Finnish LD',pd.DataFrame(r2,index=ids,columns=ids))
    ax=f.add_axes([.205,.025,.675,.263]);n=len(ids);xx,yy=np.meshgrid(np.arange(n+1)-.5,np.arange(n+1)-.5)
    masked=np.ma.masked_array(r2,mask=np.triu(np.ones_like(r2,bool),k=1))
    ldcm=LinearSegmentedColormap.from_list('pairwise r2',['#EDF4EE','#86C9BD','#20879B','#554486','#961E52'])
    ax.pcolormesh((xx+yy)/2,(yy-xx),masked,cmap=ldcm,vmin=0,vmax=1,linewidth=0,edgecolors='none',antialiased=False)
    ax.set(xlim=(-.5,n-.5),ylim=(n+1,-1.6));ax.axis('off')
    for allele,_,mk,co in alleles:ax.plot(ids.index(allele),-.85,marker=mk,color=co,ms=2.8)
    ia,ib=sorted([ids.index(allele) for allele,_,_,_ in alleles])
    ax.scatter((ia+ib)/2,ib-ia,marker='D',s=22,fc='none',ec='#181F38',lw=.85,zorder=4)
    f.text(.103,.108,f'◇ {r2[ia,ib]:.3f}',fontsize=6.35,color=INKBLUE,weight='bold')
    f.text(.103,.065,f'{n} variants',fontsize=5.8,color=INKBLUE,weight='bold');f.text(.103,.039,'FIN · n = 99',fontsize=5.6,color=G)
    cb=scalebar(f,mpl.cm.ScalarMappable(norm=Normalize(0,1),cmap=ldcm),[.67,.06,.25,.015],[0,1])
    f.text(.795,.087,'Pairwise r²',ha='center',fontsize=5.55,color=INKBLUE)

def proteins(p):
    f=fresh(p,'b',True);d=t('Rat screen').dropna(subset=['logFC','p_value','q_value','AveExpr']).copy()
    assert len(d)==5912 and (d.p_value>0).all()
    a=f.add_axes([.17,.34,.79,.52]);x=d.logFC.to_numpy();y=-np.log10(d.p_value.to_numpy())
    # Density represents actual protein groups; extreme points always remain visible.
    from matplotlib.colors import LogNorm
    base=a.hexbin(x,y,gridsize=(66,44),mincnt=1,linewidths=0,cmap=LinearSegmentedColormap.from_list('screen density',['#B3C6D1','#61B0BA','#3578A2','#24396B']),norm=LogNorm(),rasterized=False)
    sig=d.q_value.lt(.05);a.scatter(x[sig],y[sig],c=np.where(x[sig]>0,HOT,OCEAN),s=4.8,alpha=.78,lw=0,rasterized=True)
    cut=-np.log10(d.loc[sig,'p_value'].max());a.axhline(cut,c=G,lw=.6,ls=':')
    colors={'B3GAT3':HOT,'B3GALT6':AMBER,'SMAD3':HOT,'COL2A1':INKBLUE}
    offsets={'B3GAT3':(-7,-10),'B3GALT6':(5,-11),'SMAD3':(3,8),'COL2A1':(-5,8)}
    for gn,color in colors.items():
        q=d[d.rat_symbol.str.upper()==gn];assert len(q)==1
        hit=q.iloc[0];pt=(hit.logFC,-np.log10(hit.p_value));a.scatter(*pt,s=27,fc=color if hit.q_value<.05 else 'white',ec=color,lw=.95,zorder=5,marker='D'if hit.q_value<.05 else 'o')
        off=offsets[gn];a.annotate(gn,pt,xytext=off,textcoords='offset points',ha='right'if off[0]<0 else'left',fontsize=5.7,weight='bold',color=color,arrowprops=dict(arrowstyle='-',lw=.45,color=color))
    a.set(xlabel='Load − control (log2)',ylabel='−log10 nominal P');a.tick_params(labelsize=5.8)
    c=f.colorbar(base,cax=f.add_axes([.55,.918,.30,.015]),orientation='horizontal');c.ax.tick_params(labelsize=5.5,length=.5,pad=.5);f.text(.54,.919,'Groups / bin',ha='right',fontsize=5.8)
    f.text(.13,.960,'5,912 protein groups',fontsize=6.3,color=INKBLUE,weight='bold')
    # Each column is a protein, in abundance order, using one stripe per estimate/interval.
    d=d.sort_values(['AveExpr','accession'],kind='stable')
    d['abundance_bin']=np.floor(np.arange(len(d))*192/len(d)).astype(int)+1
    bins=d.groupby('abundance_bin')[['ci_low','logFC','ci_high']].median()
    save('8b binned effect and limits',bins)
    arr=bins.to_numpy().T;band=f.add_axes([.17,.11,.79,.097]);obj=band.imshow(arr,aspect='auto',interpolation='nearest',vmin=-1.5,vmax=1.5,cmap=BAL)
    band.set(yticks=[0,1,2],yticklabels=['Lo','Effect','Hi'],xticks=[]);clean(band);band.tick_params(labelsize=5.5)
    f.text(.17,.045,'Mean abundance → · 192 bins',fontsize=5.7);scalebar(f,obj,[.67,.061,.24,.015],[-1.5,0,1.5])
    save('8b abundance-ranked proteome',d[['accession','rat_symbol','AveExpr','ci_low','logFC','ci_high','p_value','q_value']].set_index('accession'))

