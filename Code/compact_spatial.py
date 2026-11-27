"""Spatial protein, MRI and clinical panels at native print dimensions."""
import numpy as np
import pandas as pd
from matplotlib import colors
from matplotlib.patches import Rectangle
from scipy.cluster.hierarchy import linkage,leaves_list,dendrogram
from scipy.spatial.distance import pdist
from scipy.stats import spearmanr
from edition_panels import read
NAVY='#152E4B'; TEAL='#007E84'; PINK='#BB2053'; SLATE='#61788C'; BLUE='#3E67AF'; AMBER='#C08027'
PALE='#E3EBEE'; ZONES=['OAF','IAF','NP/IAF','NP']
ZONECOL=['#B2C3CE','#628BA5','#3CAAA7','#006A74']
SPEC=colors.LinearSegmentedColormap.from_list('spatial',['#273B7A','#397BA9','#9AD8D2','#F8F5E8','#F5B681','#D7545E','#8C204E'])
SPEC.set_bad('#CED3D7')
def axis(f,box,noframe=False):
    a=f.add_axes(box)
    if noframe:a.set_axis_off()
    return a
def words(f,x,y,s,**kw):
    opts=dict(fontsize=6,color=NAVY,ha='left',va='center');opts.update(kw);return f.text(x,y,s,**opts)
def ink(a):
    a.tick_params(labelsize=5.6,pad=1,length=1.7,width=.45)
    for edge in ['left','bottom']:a.spines[edge].set_linewidth(.48);a.spines[edge].set_color('#80939D')
def clear(f,letter,rect):
    f.clear();f.set_layout_engine(None);w,h=rect[-2:];f.text(1/w,1-.45/h,letter,weight='bold',fontsize=9.8,va='top',ha='left',color='black',gid='panel-letter')
def site_profiles(f):
    d=read('Redrawn panels/Figure 5c.tsv')
    meta=read('Workbook Human anatomical samples');runs=list(read('Atlas display tables/5b complete spatial background.tsv').columns[1:])
    groupcols=[runs[i:i+11]for i in range(0,66,11)]; genes=['CHST3','ACAN','COL2A1']
    ax=axis(f,[.10,.17,.885,.57]);ax.set_axis_off()
    for i,g in enumerate(genes):
        middle=2-i
        ax.text(-.70,middle,g,ha='right',va='center',fontsize=6.4,color=TEAL if i==0 else NAVY,weight='bold')
        q=d[d.gene==g].set_index('run')
        for j,columns in enumerate(groupcols):
            x0=j*12.7
            vv=q.difference.reindex(columns).to_numpy()
            xs=x0+np.arange(11)
            ax.plot([x0-.25,x0+10.25],[middle,middle],c='#A6B5BD',lw=.5)
            for zz,(u,v) in enumerate(zip(xs,vv)):
                if not np.isfinite(v):ax.plot(u,middle,marker='x',ms=2.0,c=SLATE,mew=.6);continue
                col=PINK if v>0 else BLUE
                ax.add_patch(Rectangle((u-.44,middle-.28),.88,.18,fc=SPEC(np.clip(.5+v/4,0,1)),ec='none'))
                ax.plot([u,u],[middle,middle+np.clip(v,-3,3)*.124],color=col,lw=1.35,solid_capstyle='round')
                if zz==10:ax.scatter(u,middle+np.clip(v,-3,3)*.124,marker='D',s=9,c=col,lw=0,zorder=4)
            if i==0:
                z=meta.set_index('run').loc[columns]
                for xx,zone in zip(xs,z.zone):ax.add_patch(Rectangle((xx-.47,2.41),.94,.075,fc=ZONECOL[ZONES.index(zone)],ec='none'))
                ax.text(x0+5,2.67,z.level.iloc[0],fontsize=5.6,ha='center',color=SLATE)
    ax.set(xlim=(-1,75),ylim=(-.48,2.81))
    words(f,.12,.91,'16-year spine',color=BLUE,weight='bold');words(f,.56,.91,'59-year spine',color=PINK,weight='bold')
    words(f,.105,.079,'OAF → IAF → transition → NP',fontsize=5.6);words(f,.60,.079,'Δlog₂ LFQ   −3   |   0   |   +3',fontsize=5.6)
def atlas(f):
    raw=read('Atlas display tables/5b complete spatial background.tsv').set_index('accession')
    focal=read('Atlas display tables/5b focal matrix.tsv').set_index('gene').reindex(columns=raw.columns)
    meta=read('Workbook Human anatomical samples').set_index('run').loc[raw.columns]
    effect=read('Protein background contrasts').set_index('accession').loc[raw.index,'two_spine_effect']
    heatx=.12;heatw=.71
    a=axis(f,[heatx,.419,heatw,.375]);a.imshow(raw,aspect='auto',interpolation='nearest',vmin=-3,vmax=3,cmap=SPEC,rasterized=True)
    a.axis('off')
    for xx in [10.5,21.5,32.5,43.5,54.5]:a.axvline(xx,c='white',lw=.95 if xx==32.5 else .55)
    rank=raw.index.get_loc('Q7LGC8');aa=axis(f,[.054,.419,.060,.375]);yy=np.arange(len(effect));aa.fill_betweenx(yy,0,effect,where=effect>=0,color=TEAL);aa.fill_betweenx(yy,0,effect,where=effect<0,color=BLUE);aa.plot(effect,yy,c=NAVY,lw=.38);aa.set(ylim=(len(effect)-.5,-.5));aa.axis('off')
    a.annotate('CHST3',(.998,1-(rank+.5)/len(raw)),xycoords='axes fraction',xytext=(3,0),textcoords='offset points',va='center',color=TEAL,fontsize=5.6,weight='bold',annotation_clip=False)
    # Thin tracks distinguish anatomical compartment, level and spine before the first data row.
    t=axis(f,[heatx,.798,heatw,.027]);t.imshow([[ZONES.index(z) for z in meta.zone]],cmap=colors.ListedColormap(ZONECOL),vmin=-.5,vmax=3.5,aspect='auto',interpolation='nearest');t.axis('off')
    for i,(donor,c)in enumerate([('16 y',BLUE),('59 y',PINK)]):
        f.add_artist(Rectangle((heatx+i*heatw/2,.907),heatw/2-.006,.010,transform=f.transFigure,facecolor=c,linewidth=0));words(f,heatx+i*heatw/2,.948,donor,color=c,weight='bold')
    for i in range(6):words(f,heatx+(i+.5)*heatw/6,.862,['L3/4','L4/5','L5/S1'][i%3],ha='center',fontsize=5.6)
    # Correlation clustering; row medians supply distances only. Missing cells remain grey on display.
    feature=focal.T.fillna(focal.median(axis=1)).T
    tree=linkage(pdist(feature,metric='correlation'),method='average',optimal_ordering=True)
    order=leaves_list(tree);m=focal.iloc[order]
    ax=axis(f,[heatx,.105,heatw,.265]);ax.imshow(m,aspect='auto',interpolation='nearest',vmin=-3,vmax=3,cmap=SPEC,rasterized=True);ax.axis('off')
    for xx in [10.5,21.5,32.5,43.5,54.5]:ax.axvline(xx,c='white',lw=.7)
    for name in ['CHST3','ACAN','COL2A1','DCN']:
        i=m.index.get_loc(name);ax.text(66,i,name,fontsize=5.6,va='center',ha='left',color=TEAL if name=='CHST3' else NAVY,clip_on=False)
    den=axis(f,[.050,.105,.065,.265]);dendrogram(tree,orientation='left',no_labels=True,color_threshold=0,above_threshold_color='#657A86',ax=den);den.invert_yaxis();den.axis('off')
    words(f,.12,.393,'250 protein groups',fontsize=5.7,weight='bold');words(f,.60,.393,'11 focal proteins',fontsize=5.7)
    bar=axis(f,[.13,.046,.18,.016]);bar.imshow([np.linspace(-3,3,128)],cmap=SPEC,aspect='auto',vmin=-3,vmax=3);bar.axis('off');words(f,.33,.053,'−3   to   +3  ·  centred log₂ LFQ',fontsize=5.6)
def mri(f):
    meta=read('Workbook Human anatomical samples')
    d=read('DIPPER six spatial entries').query("donor=='aged' and gene=='CHST3'").merge(meta[['run','MRI']],on='run',validate='one_to_one').dropna(subset=['log2_LFQ','MRI'])
    assert len(d)==32
    from matplotlib.path import Path
    from matplotlib.patches import PathPatch
    a=axis(f,[.12,.38,.825,.39],True)
    ranks=d[['MRI','log2_LFQ']].rank(method='average');n=len(d)
    for k,r in d.iterrows():
        hi=(ranks.loc[k,'MRI']-1)/(n-1);lo=(ranks.loc[k,'log2_LFQ']-1)/(n-1);col=ZONECOL[ZONES.index(r.zone)]
        path=Path([(hi,1),(hi,.56),(lo,.44),(lo,0)],[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4])
        a.add_patch(PathPatch(path,fc='none',ec=col,lw=1 if r.zone=='NP' else .68,alpha=.78))
        a.scatter([hi,lo],[1,0],s=7,c=col,edgecolor='white',lw=.14,zorder=4)
    a.set(xlim=(-.035,1.035),ylim=(-.10,1.10))
    words(f,.12,.79,'MRI rank',weight='bold',fontsize=5.6);words(f,.96,.79,'low → high',ha='right',fontsize=5.6,color=SLATE)
    words(f,.12,.355,'Protein rank',weight='bold',fontsize=5.6)
    fit=axis(f,[.18,.085,.38,.185]);band=read('MRI fitted band');fit.fill_between(band.x,band.lower,band.upper,where=band.draw_shade,fc='#CCDADC',lw=0);fit.plot(band.x,band.fit,c=NAVY,lw=.65)
    for z,q in d.groupby('zone'):fit.scatter(q.MRI,q.log2_LFQ,s=3.7,color=ZONECOL[ZONES.index(z)],lw=0)
    fit.set(xticks=[.1,.6],yticks=[25,31]);fit.tick_params(labelsize=5.6,pad=.2,length=.8)
    words(f,.63,.22,'32 paired sites',fontsize=5.6,weight='bold');words(f,.63,.12,'59-year spine',fontsize=5.6,color=SLATE)
    r=read('Workbook MRI sensitivity').query("gene=='CHST3' and excluded_level=='none'").iloc[0]
    words(f,.13,.934,f'ρ {r.marginal_rho:.2f}',color=TEAL,weight='bold',fontsize=7);words(f,.53,.934,f'partial ρ {r.adjusted_partial_rank_r:.2f}',weight='bold',fontsize=6)
def mri_fingerprint(f):
    d=read('Workbook MRI sensitivity').query("excluded_level=='none'").sort_values('marginal_rho')
    a=axis(f,[.28,.235,.68,.57]);ys=np.arange(len(d))
    a.axvline(0,color='#8C9DA5',lw=.65,ls=':');a.set_axisbelow(True)
    for i,r in enumerate(d.itertuples()):
        col=TEAL if r.gene=='CHST3' else '#718A9E'
        a.plot([r.marginal_rho,r.adjusted_partial_rank_r],[i+.13,i-.13],color=col,lw=1.4,zorder=1)
        a.scatter(r.marginal_rho,i+.13,s=19,facecolor='white',edgecolor=col,lw=.8,zorder=3)
        a.scatter(r.adjusted_partial_rank_r,i-.13,s=18,c=col,marker='D',lw=0,zorder=4)
    a.set(yticks=ys,yticklabels=d.gene,xlim=(-.27,.64),xticks=[-.2,0,.3,.6],xlabel='MRI rank correlation');a.xaxis.labelpad=.6;ink(a)
    words(f,.28,.90,'○ Site',color=SLATE,fontsize=5.6);words(f,.57,.90,'◆ Adjusted',color=TEAL,fontsize=5.6)
    for lab in a.get_yticklabels():
        if lab.get_text()=='CHST3':lab.set_color(TEAL);lab.set_weight('bold')
def clinical(f):
    x=read('Xu human NP CHST3 values');j=read('Joyce CHST3 specimens');j=j[j.tissue=='NP']
    cases=x[x.group.str.contains('Herniation')].sort_values('sample');ref=x[x.group.str.contains('Trauma')].sort_values('sample')
    ill=j[j.state=='D'].sort_values('column');well=j[j.state=='H'].sort_values('column')
    m1=np.log2(cases.intensity.to_numpy()[:,None]/ref.intensity.to_numpy()[None,:]);m2=ill.within_protein_z.to_numpy()[:,None]-well.within_protein_z.to_numpy()[None,:]
    summary=[np.log2(cases.intensity.mean()/ref.intensity.mean()),ill.within_protein_z.mean()-well.within_protein_z.mean()]
    recorded=[]
    for k,(m,names,controls) in enumerate([(m1,cases['sample'],ref['sample']),(m2,ill.column,well.column)]):
        loc=[.09,.296,.27,.455] if k==0 else [.57,.296,.32,.455];a=axis(f,loc)
        lim=np.max(abs(m));a.imshow(m,vmin=-lim,vmax=lim,cmap=SPEC,aspect='auto',interpolation='nearest')
        a.set_xticks([]);a.set_yticks([]);a.spines[:].set_visible(False)
        a.set_xticks(np.arange(m.shape[1]-1)+.5,minor=True);a.set_yticks(np.arange(m.shape[0]-1)+.5,minor=True);a.grid(which='minor',color='white',lw=.6);a.tick_params(which='minor',length=0)
        words(f,loc[0],.87,['Isolated NP cells   3 × 3','Intact NP tissue   6 × 5'][k],weight='bold');cb=axis(f,[loc[0]+.012,.225,loc[2]-.024,.024]);cb.imshow([np.linspace(-1,1,64)],cmap=SPEC,aspect='auto',vmin=-1,vmax=1);cb.axis('off');words(f,loc[0]+loc[2]/2,.17,f'−{lim:.1f}     0     +{lim:.1f}',fontsize=5.6,ha='center');words(f,loc[0]+.002,.060,['Herniation × trauma','Degenerated × healthy'][k],fontsize=5.6)
        words(f,loc[0]+loc[2]+.018,.53,f'{summary[k]:+.2f}',weight='bold',color=PINK if summary[k]>0 else BLUE)
        words(f,loc[0]+loc[2]+.018,.35,['log₂','SD'][k],fontsize=5.6)
        for i,s1 in enumerate(names):
            for h,s0 in enumerate(controls):recorded.append((['Isolated cells','Intact NP'][k],s1,s0,m[i,h],summary[k],['log2 ratio of intensities','within-protein z difference'][k]))
    return pd.DataFrame(recorded,columns=['assay','index_specimen','reference_specimen','pairwise_contrast','group_contrast','scale'])

