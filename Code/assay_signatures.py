from atlas_forms import *

def rescue(p):
    d=pd.read_csv(SRC/'Atlas display tables/S3a assay ranges.tsv',sep='\t')
    names=['cell_lysate_B3GALT6_activity','endogenous_GAG','4MUX_nominal_lower','4MUX_nominal_higher','cotransfected_decorin_His']
    cols=['WT','Y182C','D207H','G217S','GlcAT-I','Mock']
    f=panel(p,'a',d,'Five readouts of each H7 construct are displayed on fixed radial axes. Radius gives percent of the assay-specific WT mean, with guide circles at 100% and 220%. Coloured points give means, open diamonds medians, and radial whiskers the reported ranges. An unmeasured axis is left open. Axes proceed clockwise from the top through lysate activity, endogenous GAG, lower and higher 4-MUX, and decorin.')
    th=np.linspace(np.pi/2,np.pi/2-2*np.pi,5,endpoint=False);angles=np.linspace(0,2*np.pi,160)
    for ix,cn in enumerate(cols):
        xx=.045+(ix%3)*.322;yy=.545-(ix//3)*.36
        a=layer(f,[xx,yy,.285,.29]);bare(a);a.set_aspect('equal');a.set(xlim=(-255,255),ylim=(-255,255))
        for rad in [100,220]:a.plot(rad*np.cos(angles),rad*np.sin(angles),c='#BDCBCC',lw=.55,ls='--' if rad==100 else '-')
        v=d[d.group=='H7-'+cn].set_index('readout').reindex(names);mx=v.WT_relative_mean_pct.to_numpy();co=PALETTE[ix]
        for j,ang in enumerate(th):
            u=np.array([np.cos(ang),np.sin(ang)]);a.plot([0,220*u[0]],[0,220*u[1]],color='#CEDADB',lw=.48)
            row=v.iloc[j]
            if np.isfinite(row.WT_relative_mean_pct):
                a.plot([row.min_percent*u[0],row.max_percent*u[0]],[row.min_percent*u[1],row.max_percent*u[1]],c=co,lw=1.7)
                a.scatter(row.median_percent*u[0],row.median_percent*u[1],s=12,marker='D',facecolor='white',edgecolor=co,lw=.55,zorder=4)
        x=mx*np.cos(th);y=mx*np.sin(th)
        if np.isfinite(mx).all():a.fill(x,y,fc=co,alpha=.17)
        a.plot(np.r_[x,x[0]],np.r_[y,y[0]],c=co,lw=.9);a.scatter(x,y,s=10,c=co,zorder=3)
        a.text(0,-263,cn,ha='center',va='center',fontsize=6.2,weight='bold',color=co)
    txt(f,.12,.93,'Clockwise   Lysate  ·  GAG  ·  4-MUX low  ·  4-MUX high  ·  Decorin',fontsize=6.3)
    txt(f,.10,.083,'Dashed circle   100% WT',fontsize=6.1);txt(f,.57,.083,'Outer circle   220%',fontsize=6.1)
    txt(f,.10,.037,'●  Mean       ◇  Median       Whisker  min–max',fontsize=6.1)

def variants(p):
    q=t('FG tuples').copy();nom=t('FG nominations').sort_values('union_component_mass',ascending=False)
    lead=t('FG members').sort_values('cs_specific_prob',ascending=False).drop_duplicates('source_cs_id').set_index('source_cs_id').position
    q['relative_kb']=(q.position-q.source_cs_id.map(lead))/1000
    f=panel(p,'a',q,'Position and posterior probability of nominated variant–gene memberships. Rows follow the 15 contact- and model-supported gene nominations, ordered by their union posterior mass. Each symbol represents an annotated variant at its signed distance from the corresponding credible-set lead. Colour marks contact only, model only or both. Area scales with member probability. The aligned right strip gives total union mass for the nomination.')
    a=layer(f,[.19,.20,.61,.66]);names=[]
    for i,r in enumerate(nom.itertuples()):
        sub=q[(q.source_cs_id==r.source_cs_id)&(q.gene_id==r.gene_id)&(q.contact_positive|q.model_positive)].copy()
        if not len(sub):continue
        a.hlines(i,sub.relative_kb.min(),sub.relative_kb.max(),color=NEUTRAL,lw=.55)
        colors=np.select([sub.contact_positive&sub.model_positive,sub.contact_positive],[RED,BLUE],default=GOLD)
        a.scatter(sub.relative_kb,np.repeat(i,len(sub)),c=colors,s=2+75*sub.component_probability,edgecolors='none',alpha=.8);names.append(r.gene_symbol)
    a.axvline(0,color=G,ls=':',lw=.65);a.set(ylim=(len(nom)-.4,-.65),yticks=range(len(nom)),yticklabels=nom.gene_symbol,xlabel='Distance from set lead (kb)');a.tick_params(labelsize=5.6)
    aa=layer(f,[.83,.20,.12,.66]);im=cells(aa,nom[['union_component_mass']],None,None,(0,1),SEA)
    txt(f,.14,.92,'Contact',color=BLUE,weight='bold');txt(f,.42,.92,'Model',color=GOLD,weight='bold');txt(f,.62,.92,'Both',color=RED,weight='bold')
    txt(f,.83,.87,'Mass',fontsize=5.6);scalebar(f,im,[.69,.065,.20,.019],[0,1])

def donor_detection(p):
    q=t('NP joint transcript detection').set_index('donor').copy();q['Both']=q.double_positive
    q['C only']=q.CHST3_positive-q.Both;q['A only']=q.ACAN_positive-q.Both;q['Neither']=q.cells-q.Both-q['C only']-q['A only']
    q['ratio']=q.Both/(q.CHST3_positive*q.ACAN_positive/q.cells);q=q.sort_values('ratio')
    f=panel(p,'k',q,'Joint CHST3 and ACAN detection in 11 dissected donors. Each four-cell row divides the donor’s cells into neither, ACAN only, CHST3 only and both-positive categories. Colour gives percent within donor. The aligned right strip gives observed double detection divided by that expected from the two donor-specific marginal frequencies.')
    a=layer(f,[.22,.29,.51,.54]);m=q[['Neither','A only','C only','Both']].div(q.cells,axis=0)*100
    im=cells(a,m,['−','A','C','AC'],None,(0,100),SEA)
    a.set_yticks([0,5,10],q.index[[0,5,10]],fontsize=5.6);b=layer(f,[.80,.29,.13,.54]);im2=cells(b,q[['ratio']],None,None,(0,max(2,q.ratio.max())),BAL)
    txt(f,.21,.86,'Cell fraction',fontsize=5.7);txt(f,.76,.86,'O/E',fontsize=5.6)
    scalebar(f,im,[.24,.12,.40,.021],[0,100]);txt(f,.69,.11,'%',fontsize=5.6)
    for i,x in enumerate(q.ratio):b.text(0,i,f'{x:.1f}',ha='center',va='center',fontsize=5.6,color='white' if x>1.55 else INK)
    b.set_xticks([0],['O/E'],fontsize=5.6)

