from atlas_forms import *

def spatial_disc(p):
    s=ordered_sites();w=t('Workbook Human spatial LFQ');genes=['CHST3','ACAN','COL2A1'];r=[]
    for gene in genes:
        hit=w[w.gene.eq(gene)]
        assert len(hit)==1
        v=hit.iloc[0][s.index].astype(float)
        for (dn,lv),block in s.groupby(['donor','level'],sort=False):
            baseline=v.loc[block.index[block.zone.eq('OAF')]].median()
            for run,b in block.iterrows():
                r.append([gene,dn,lv,b.zone,b.direction,run,v[run],baseline,v[run]-baseline])
    d=pd.DataFrame(r,columns=['gene','donor','level','zone','direction','run','log2_LFQ','outer_AF_median','difference'])
    f=panel(p,'c',d,'Eleven anatomical positions in each of six lumbar discs, shown separately for CHST3, ACAN and COL2A1. Each observed site is centred against the outer-AF median of its own protein and disc. Crosses mark unavailable values. Ovals indicate schematic sampling positions, with anterior at the top. The colour scale saturates at ±3 log2 units.')
    keys=position_keys();norm=mpl.colors.Normalize(-3,3);groups=list(s.groupby(['donor','level'],sort=False).groups)
    groups=[(dn,lv)for dn in ['young','aged']for lv in ['L3/4','L4/5','L5/S1']]
    for i,g in enumerate(genes):
        txt(f,.012,.67-i*.225,g,color=RED if i==0 else INK,weight='bold',fontsize=6.2)
        for j,(dn,lv) in enumerate(groups):
            q=d[(d.gene==g)&(d.donor==dn)&(d.level==lv)]
            a=layer(f,[.143+j*.139,.575-i*.227,.129,.22]);anatomy(a,q.difference,[keys[k] for k in zip(q.zone,q.direction)],norm)
            if i==0:txt(f,.204+j*.139,.81,lv,ha='center',fontsize=5.6)
    txt(f,.325,.923,'16 years',color=BLUE,weight='bold');txt(f,.738,.923,'59 years',color=RED,weight='bold')
    norm_key(f,[.18,.086,.20,.033],-3,3,BAL,None);txt(f,.44,.071,'log₂ LFQ relative to same-level outer AF',fontsize=6)
    d=old(5,'h');m=d.pivot(index=['spine','level'],columns='reference',values='delta')[['Deposited','All ref.','Non-COL ref.']]
    f=panel(p,'h',m,'Central-minus-outer-AF CHST3 in each lumbar disc, using deposited LFQ, site-median normalization, and normalization excluding four collagen chains. Tile colour and printed values give the signed difference. The outlined cell marks the sign reversal in L4/5 in the older spine.')
    a=layer(f,[.21,.22,.73,.64]);lim=np.ceil(np.abs(m.to_numpy()).max());im=cells(a,m,['Raw','All','Non-COL'],[('59' if dn=='aged' else '16')+'·'+lv for dn,lv in m.index],(-lim,lim))
    for i,row in enumerate(m.to_numpy()):
        for j,x in enumerate(row):
            a.text(j,i,f'{x:+.1f}',ha='center',va='center',color='white' if abs(x)>.68*lim else INK,fontsize=5.8)
    i=m.index.get_loc(('aged','L4/5'));a.add_patch(mpl.patches.Rectangle((1.54,i-.46),.91,.92,fill=False,ec=RED,lw=1.3))
    norm_key(f,[.32,.075,.25,.023],-lim,lim,BAL,None);txt(f,.65,.062,'Δlog₂ LFQ',fontsize=6)
    d=old(5,'n',True);v=d.set_index('run').loc[s.index].copy();v['direct']=np.where(v.n_direct_unique.gt(0),1,0)
    f=panel(p,'n',v,'Site-matched CHST3 log2 LFQ and direct peptide evidence. Within each lumbar level the two tracks follow the same 11 anatomical positions. Grey marks unquantified abundance. The right-hand track encodes the number of directly identified unique peptides.')
    m=v.log2_LFQ.to_numpy().reshape(6,11);support=v.n_direct_unique.to_numpy().reshape(6,11);a=layer(f,[.15,.27,.45,.55]);im=cells(a,m,None,['16·3/4','16·4/5','16·5/S1','59·3/4','59·4/5','59·5/S1'],(np.floor(np.nanmin(m)),np.ceil(np.nanmax(m))),SEA)
    aa=layer(f,[.64,.27,.32,.55]);mx=np.nanmax(support);im2=cells(aa,support,None,None,(0,mx),SEA)
    for ax in (a,aa):ax.axhline(2.5,c='white',lw=1)
    txt(f,.20,.88,'CHST3 abundance',fontsize=5.8);txt(f,.64,.88,'Direct peptides',fontsize=5.8)
    scalebar(f,im,[.22,.11,.25,.03],im.get_clim());scalebar(f,im2,[.67,.11,.20,.03],[0,mx])
    d=old(5,'m',True);f=panel(p,'m',d,'CHST3 outer-AF asymmetry in two anatomical directions. A pair of orthogonal axes represents left-minus-right and anterior-minus-posterior log2 LFQ. If one component is missing, a cross marks the observed component on its own axis. All six glyphs share the same scale.')
    scale=max(np.nanmax(np.abs(d.to_numpy())),.01)
    for j,(label,(x,y)) in enumerate(d.iterrows()):
        a=layer(f,[.06+j*.153,.23,.143,.55]);a.set(xlim=(-scale*1.1,scale*1.1),ylim=(-scale*1.1,scale*1.1));bare(a);a.axhline(0,c=NEUTRAL,lw=.5);a.axvline(0,c=NEUTRAL,lw=.5)
        col=RED if label.startswith('O') else BLUE
        if np.isfinite(x) and np.isfinite(y):
            a.annotate('',(x,y),(0,0),arrowprops=dict(arrowstyle='-|>',color=col,lw=1.35,shrinkA=0,shrinkB=0))
        else:
            if np.isfinite(x):a.scatter(x,0,c=col,s=12,marker='x')
            if np.isfinite(y):a.scatter(0,y,c=col,s=12,marker='x')
        txt(f,.128+j*.153,.13,label.replace('O ','59·').replace('Y ','16·'),ha='center',fontsize=5.6)
    txt(f,.16,.88,'x  Left − right',color=BLUE,fontsize=5.9);txt(f,.53,.88,'y  Anterior − posterior',color=RED,fontsize=5.9)
    txt(f,.49,.03,f'Shared range ±{scale:.1f} log₂ LFQ',ha='center',fontsize=5.6)

def glycan(p):
    from assay_portraits import urine
    urine(p)
    d=t('Gurr matched levels').set_index('level')
    x='cs4_nmol_mg_NP_over_AF';y='cs6_nmol_mg_NP_over_AF'
    q=d.dropna(subset=[x,y]);f=panel(p,'d',d,'Paired enrichment in mono-4S (horizontal) and mono-6S (vertical) across seven complete disc levels. Diagonal contours indicate equal values of the NP-to-AF positional-ratio contrast on log2 coordinates. At L2/3 the 4S and 6S amount contrasts are 5.83 and 2.88, giving a 6S:4S contrast of 0.49. Measurements are from one human spine.')
    ax=layer(f,[.18,.27,.75,.60]);xx=np.log2(q[x]);yy=np.log2(q[y]);vmax=np.ceil(max(xx.max(),yy.max())+.15);lo=-.4
    grid=np.linspace(lo,vmax,150);X,Y=np.meshgrid(grid,grid);ax.contourf(X,Y,Y-X,levels=[-12,-2,-1,0,1,2,12],colors=['#DCE8F1','#DCE9F1','#EAF1F5','#F3E4E7','#EDCED6','#EAC2CD'])
    for delta in [-1,0,1]:ax.plot(grid,grid+delta,c='white' if delta else G,lw=1 if delta==0 else .7,ls='--' if delta else '-')
    ax.scatter(xx,yy,c=TEAL,edgecolors='white',lw=.8,s=30,zorder=4)
    ax.scatter(xx['L2/3'],yy['L2/3'],marker='D',c=RED,edgecolors='white',lw=.7,s=49,zorder=5)
    ax.annotate('L2/3',(xx['L2/3'],yy['L2/3']),xytext=(2,-10),textcoords='offset points',fontsize=7,weight='bold',color=RED)
    ax.set(xlim=(lo,vmax),ylim=(lo,vmax),xticks=range(int(vmax)+1),yticks=range(int(vmax)+1),xlabel='Mono-4S amount · log₂(NP/AF)',ylabel='Mono-6S amount · log₂(NP/AF)')
    txt(f,.16,.924,'6S:4S increases',color='#9C3A58',fontsize=6.5);txt(f,.62,.924,'6S:4S decreases',color=BLUE,fontsize=6.5)
    txt(f,.50,.045,'2.88 ÷ 5.83 = 0.49×',ha='center',fontsize=10,weight='bold',color=RED)
    m=old(6,'n',True);f=panel(p,'n',m,'Signed additive decomposition on the log2 scale for all seven complete levels. The displacement from zero to the square is the pool-size contribution. Displacement from square to diamond adds the 6S molar-fraction contribution. The diamond marks the observed 6S amount contrast.')
    a=layer(f,[.065,.29,.90,.53]);xs=np.arange(len(m))
    for j,(_,row) in enumerate(m.iterrows()):
        base,frac,net=row.to_numpy();assert abs(base+frac-net)<1e-7
        a.vlines(j-.12,0,base,color=BLUE,lw=2.7);a.plot([j-.12,j+.12],[base,net],c=RED if frac<0 else TEAL,lw=1.6);a.scatter(j-.12,base,s=12,c=BLUE,marker='s');a.scatter(j+.12,net,s=22,c=RED if frac<0 else TEAL,marker='D',edgecolors='white',lw=.4)
    a.axhline(0,c=G,lw=.45);a.set(ylabel='log₂ NP/AF',xticks=xs,xticklabels=m.index);txt(f,.19,.88,'■  Pool size',color=BLUE);txt(f,.42,.88,'◆  Final 6S amount',color=TEAL);txt(f,.66,.88,'Falling 6S fraction',color=RED)
    m=old(6,'f');f=panel(p,'f',m,'Regional total disaccharide amount by anatomically ordered level. Each observed disc is represented by two half-discs, with area proportional to amount on a common scale. NP and AF are shown above and below the central line. A cross denotes an unmeasured region.')
    a=layer(f,[.07,.26,.88,.53]);scale=np.nanmax(m.to_numpy());a.set(xlim=(-.65,len(m)-.35),ylim=(-1,1));a.axhline(0,c=NEUTRAL,lw=.65)
    for j,(idx,row) in enumerate(m.iterrows()):
        for k,angle,sign,col in [('AF',180,-1,BLUE),('NP',0,1,RED)]:
            v=row[k]
            if pd.isna(v):a.scatter(j,sign*.25,c=G,marker='x',s=10);continue
            rad=.46*np.sqrt(v/scale);ang=np.linspace(np.deg2rad(angle),np.deg2rad(angle+180),51)
            a.fill(np.r_[j,j+rad*np.cos(ang),j],np.r_[0,1.85*rad*np.sin(ang),0],color=col,ec='white',lw=.3)
    a.set(yticks=[],xticks=range(len(m)),xticklabels=m.index);plt.setp(a.get_xticklabels(),rotation=48,ha='right',rotation_mode='anchor',fontsize=5.6);a.spines[:].set_visible(False)
    txt(f,.10,.86,'NP',color=RED,weight='bold');txt(f,.25,.86,'AF',color=BLUE,weight='bold');txt(f,.42,.86,f'Area · max {scale:.0f} nmol/mg',fontsize=5.6)
    d=t('Human disc disaccharide composition');m=d.pivot(index=['region','age_stratum'],columns='species',values='reported_percent')
    f=panel(p,'i',m,'Age-stratified human disc chemistry for the measured 4S, 6S and unsulfated products. The three strips within each column preserve the source molar percentages on a shared scale. NP, anterior AF and posterior AF retain distinct columns for middle-aged (M) and older (O) tissue.')
    a=layer(f,[.15,.30,.79,.51]);v=m.T;im=cells(a,v,[s[1][:1]for s in m.index],v.index,(0,100),SEA)
    for j,reg in enumerate(m.index.get_level_values(0).unique()):txt(f,.275+j*.267,.85,reg.replace('Anterior ','A-').replace('Posterior ','P-'),ha='center',fontsize=5.6)
    a.axvline(1.5,c='white',lw=1);a.axvline(3.5,c='white',lw=1);scalebar(f,im,[.31,.13,.40,.032],[0,100],'Molar fraction (%)')

