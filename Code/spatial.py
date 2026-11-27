from studio import *
from matplotlib.patches import Ellipse
from scipy.cluster.hierarchy import linkage,dendrogram
from scipy.spatial.distance import squareform
ZONES=['OAF','IAF','NP/IAF','NP'];ZCOLOR=['#53677B','#E4AD57','#66B5AD',C];LEVELS=['L3/4','L4/5','L5/S1'];DON=['young','aged'];tones=[B,R]
def draw(page):
    s=t('Workbook Human anatomical samples').set_index('run');x=t('Workbook Human spatial LFQ').set_index('gene');ch=x.loc['CHST3',s.index];df=s.copy();df['CHST3']=ch
    f=page.custom('a')
    from spine_art import spine
    spine(f.add_axes([.01,.18,.33,.58]))
    a=f.add_axes([.29,.13,.71,.71]);a.axis('off');a.set(xlim=(-1.31,1.31),ylim=(-1.19,2.62),aspect='equal')
    pos={'Left':(-1,0),'Right':(1,0),'Anterior':(0,1),'Posterior':(0,-1),'central':(0,0)};rad=[.89,.60,.35,0]
    ag=df.groupby(['donor','zone','direction']).CHST3.median();norm=Normalize(np.floor(ag.min()),np.ceil(ag.max()));assert len(ag)==22
    for j,(dn,y)in enumerate(zip(DON,[1.55,-.27])):
        a.text(-1.08,y+.73,['16-year spine','59-year spine'][j],color=tones[j],weight='bold',fontsize=6.5)
        for h,w,fc in [(1.35,2.20,'#E6BFA9'),(1.26,2.08,'#F4DDC9'),(1.17,1.97,'#EACCB8'),(1.09,1.86,'#F4E6D3'),(.82,1.50,'#A9CFCB'),(.55,1.04,'#D6EDF0')]:a.add_patch(Ellipse((0,y),w,h,fc=fc,ec='#94A7A2',lw=.38))
        for (zone,dir_),val in ag.loc[dn].items():
            dx,dy=pos[dir_];radius=rad[ZONES.index(zone)];a.scatter(radius*dx,y+radius*dy*.66,c=[SEQ(norm(val))],s=15,ec=INK,lw=.4)
    f.text(.035,.855,'11 sites / level · 3 levels / spine',fontsize=5.9,color=G)
    b=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=SEQ),cax=f.add_axes([.17,.086,.63,.021]),orientation='horizontal');b.ax.tick_params(labelsize=5.7,length=1,pad=.4);f.text(.5,.008,'CHST3 · median log2 LFQ',ha='center',fontsize=6)
    f=page.custom('b')
    patterns=[('OAF',z)for z in ['Left','Anterior','Posterior','Right']]+[('IAF',z)for z in ['Left','Right']]+[('NP/IAF',z)for z in ['Left','Anterior','Posterior','Right']]+[('NP','central')]
    rr=s.reset_index().set_index(['donor','level','zone','direction']);runs=[rr.at[(dn,l,z,d),'run']for dn in DON for l in LEVELS for z,d in patterns];assert len(set(runs))==66
    gs=['CHST3','ACAN','COL2A1','HAPLN1','DCN','BGN','LUM','PRELP','COL11A1','CHPF','CALR','B3GALT6','B3GAT3','SMAD3']
    z=x[x.index.isin(gs)][runs];z=z.loc[z.notna().sum(axis=1)>=24];cor=z.T.corr(min_periods=12);tree=dendrogram(linkage(squareform(np.clip(1-cor.to_numpy(),0,2),checks=False),method='average',optimal_ordering=True),no_plot=True);z=z.iloc[tree['leaves']];z=z.sub(z.median(axis=1),axis=0)
    a=f.add_axes([.145,.168,.78,.534]);im=a.imshow(z,aspect='auto',interpolation='nearest',cmap=DIV.with_extremes(bad='#DADFE1'),vmin=-3,vmax=3);clean(a);a.set(xticks=[],yticks=range(len(z)),yticklabels=z.index);a.tick_params(labelsize=6.4)
    for i in range(1,6):a.axvline(11*i-.5,c='white',lw=1.28 if i==3 else .65)
    for tck in a.get_yticklabels():
        if tck.get_text() in ['CHST3','ACAN','COL2A1']:tck.set_weight('bold')
    de=f.add_axes([.93,.168,.055,.534]);de.axis('off')
    for ys,xs in zip(tree['icoord'],tree['dcoord']):de.plot(xs,(np.asarray(ys)-5)/10,c=G,lw=.55)
    de.set_ylim(len(z)-.5,-.5)
    ann=f.add_axes([.145,.722,.78,.030]);ann.imshow(np.array([mpl.colors.to_rgb(ZCOLOR[ZONES.index(s.at[k,'zone'])])for k in runs])[None,:,:],aspect='auto',interpolation='nearest');ann.axis('off')
    for i in range(6):f.text(.145+(.5+i)*.78/6,.774,LEVELS[i%3],ha='center',fontsize=6.15)
    for j in range(2):
        f.text(.145+(.5+j)*.78/2,.84,['16 years','59 years'][j],ha='center',color=tones[j],weight='bold',fontsize=6.7)
    for j,zone in enumerate(ZONES):f.text(.06+j*.135,.075,zone,color=ZCOLOR[j],weight='bold',fontsize=5.9)
    b=f.colorbar(im,cax=f.add_axes([.68,.088,.23,.017]),orientation='horizontal',ticks=[-3,0,3]);b.ax.tick_params(labelsize=5.5,length=1,pad=.5);f.text(.69,.006,'Centred log2 LFQ',fontsize=5.6)
    f=page.custom('c');med=t('Workbook Anatomical medians')
    for j,g in enumerate(['CHST3','ACAN','COL2A1']):
        a=f.add_axes([.115+j*.296,.22,.256,.48]);m=med[med.gene==g].pivot(index=['donor','level'],columns='zone',values='median_log2_LFQ')[ZONES];m=m.sub(m.OAF,axis=0)
        for i,dn in enumerate(DON):
            sub=m.loc[dn]
            for _,vals in sub.iterrows():a.plot(range(4),vals,c=tones[i],lw=.55,alpha=.48)
            a.plot(range(4),sub.median(),marker='o' if i==0 else 'D',ls='-' if i==0 else '--',ms=2.8,c=tones[i],lw=1.2)
        a.set(xticks=range(4),xticklabels=['O','I','Tr','N'],ylim=(-2.4,4.25));a.tick_params(labelsize=5.7);a.set_title(g,fontsize=6.6,pad=2.0);a.axhline(0,c=G,lw=.4,ls=':')
        if j==0:a.set_ylabel('Δlog2 LFQ',fontsize=6)
        else:a.tick_params(labelleft=False)
    f.text(.10,.014,'O outer AF   I inner AF   Tr transition   N central NP',fontsize=5.9)
    a=page.axis('d');points=df.dropna(subset=['MRI','CHST3']);assert len(points)==32
    band=pd.read_csv(SRC/'MRI fitted band.tsv',sep='\t');ok=band.draw_shade
    a.fill_between(band.x,band.lower,band.upper,where=ok,color='#BDCBD0',alpha=.45,lw=0);a.plot(band.x,band.fit,c=INK,lw=.85)
    for key,col,mk in zip(ZONES,ZCOLOR,['s','^','D','o']):
        d=points[points.zone==key];a.scatter(d.MRI,d.CHST3,color=col,marker=mk,s=15,ec='white',lw=.3)
    a.set(xlabel='MRI signal (a.u.)',ylabel='CHST3 log2 LFQ');text_note(a,.02,.97,'32 sites · 59-year spine',va='top',color=G)
    a=page.axis('e');cover=t('Workbook ACAN domain coverage');dom=cover[['region','start','end']].drop_duplicates().sort_values('start');iv=t('Workbook ACAN peptide positions');site=t('Workbook Site annotations')
    dd=t('Workbook Focal human peptides').query("gene=='ACAN' and zone=='NP' and direct_MS2==True").merge(iv,on='sequence',validate='many_to_one')
    for j,q in enumerate(dom.itertuples()):
        a.axvspan(q.start,q.end,fc='#E7F0F1' if j%2==0 else '#F5EEE0',zorder=-1);a.text((q.start+q.end)/2,6.62,q.region,ha='center',fontsize=5.65,color=INK)
    for j,(dn,l) in enumerate([(dn,l)for dn in DON for l in LEVELS]):
        q=dd[(dd.donor==dn)&(dd.level==l)];a.hlines(5-j,1,2530,color='#C7D1D4',lw=.4);a.hlines([5-j]*len(q),q.canonical_start,q.canonical_end,color=tones[j//3],lw=1.7)
    a.vlines(site.pos,5.55,6.26,color=G,lw=.4);a.vlines(site[site.comment.str.contains('chondroitin',case=False,na=False)].pos,5.34,6.52,color=Y,lw=.8)
    a.set(xlim=(1,2530),ylim=(-.45,7.25),yticks=[1,4],yticklabels=['59 y','16 y'],xlabel='Aggrecan amino-acid position');a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
    for key,src in [('f','Xu human NP CHST3 values'),('g','Joyce CHST3 specimens')]:
        a=page.axis(key);d=t(src)
        if key=='f':groups=[z.intensity/1e8 for _,z in d.groupby('group',sort=False)];groups=[d[d.group.str.contains('Trauma')].intensity/1e8,d[d.group.str.contains('Herniation')].intensity/1e8];labels=['I','IV–V'];unit='10⁸ a.u.'
        else:groups=[d[(d.state==cond)&(d.tissue==tt)].within_protein_z for cond in ['H','D']for tt in ['AF','NP']];labels=['AF H','NP H','AF D','NP D'];unit='CHST3 z'
        for j,v in enumerate(groups):
            col=PAL[j%6];a.errorbar(j,v.mean(),yerr=v.std(),c=INK,fmt='_',ms=7,capsize=2,lw=.8);a.scatter(j+np.linspace(-.16,.16,len(v)),v,c=col,s=9,alpha=.8,lw=.2,edgecolor='white')
        a.set_xticks(range(len(labels)),labels,rotation=25 if key=='g' else 0,ha='right' if key=='g' else 'center');a.set_ylabel(unit)

