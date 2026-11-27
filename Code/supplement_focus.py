from studio import *
from details import fresh
def h7(p):
    f=fresh(p,'a',True);d=t('H7 acceptor means')
    order=['H7-WT','H7-Y182C','H7-D207H','H7-G217S','H7-GlcAT-I','H7-Mock']
    keys=['cell_lysate_B3GALT6_activity','endogenous_GAG','4MUX_nominal_lower','4MUX_nominal_higher','cotransfected_decorin_His']
    vals=d.pivot(index='group',columns='readout',values='WT_relative_mean_pct').loc[order,keys]
    a=f.add_axes([.17,.43,.80,.48]);a.imshow(vals,aspect='auto',interpolation='nearest',cmap=SEQ.with_extremes(bad='#DDE2E5'),vmin=0,vmax=np.nanmax(vals))
    a.set(xticks=range(5),xticklabels=['Lysate','Endog. GAG','4-MUX low','4-MUX high','Decorin'],yticks=range(6),yticklabels=[x[3:]for x in order]);clean(a)
    for (i,j),v in np.ndenumerate(vals.to_numpy()):
        a.text(j,i,'NA' if pd.isna(v)else f'{v:.1f}',ha='center',va='center',color='white' if v>71 else INK,fontsize=6.5,weight='bold'if i in [1,4]else'normal')
    a.text(0,1.045,'Assay-specific WT = 100%',transform=a.transAxes,fontsize=6.25,color=G)
    a=f.add_axes([.16,.12,.80,.21]);vv=vals.iloc[:,[0,1,4]]
    for i,co in enumerate([Y,C,B]):
        a.plot(np.arange(6)+(i-1)*.08,vv.iloc[:,i],ls='',marker=['s','o','D'][i],c=co,ms=3,label=['Activity','Endogenous GAG','Decorin GAG'][i])
    a.axhline(100,c=G,lw=.55,ls=':');a.set(xticks=range(6),xticklabels=[x[3:]for x in order],ylabel='Recovery (%)',ylim=(-5,126));a.tick_params(axis='x',labelrotation=25,labelsize=5.55)
    a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=3,handlelength=.7,handletextpad=.25,columnspacing=.45,fontsize=5.55)
def coverage(p):
    f=fresh(p,'c',True);d=t('DIPPER six spatial entries');gs=['B3GALT6','B3GAT3','CHST3','SMAD3','PAPSS1','PAPSS2'];md=d[d.gene=='CHST3'].copy();zones=['NP','NP/IAF','IAF','OAF'];md['zord']=md.zone.map(dict(zip(zones,range(4))));md=md.sort_values(['donor','level','zord','run']);mat=d.pivot(index='gene',columns='run',values='log2_LFQ').loc[gs,md.run]
    assert len(md)==66 and mat.shape==(6,66)
    a=f.add_axes([.14,.46,.83,.40]);im=a.imshow(mat,cmap=SEQ.with_extremes(bad='#E3E7E8'),aspect='auto',interpolation='nearest');clean(a)
    a.set(yticks=range(6),yticklabels=gs,xticks=np.arange(6)*11+5,xticklabels=[g.level.iloc[0] for _,g in md.groupby(['donor','level'],sort=False)]);a.tick_params(labelsize=5.8)
    for i in range(1,6):a.axvline(i*11-.5,c='white',lw=1.65 if i==3 else .72)
    f.text(.355,.90,'59 y · three levels',ha='center',color=R,fontsize=6.5);f.text(.765,.90,'16 y · three levels',ha='center',color=B,fontsize=6.5)
    cb=f.colorbar(im,cax=f.add_axes([.625,.351,.29,.016]),orientation='horizontal');cb.ax.tick_params(labelsize=5.5,pad=.25,length=1);f.text(.61,.356,'Deposited log2 LFQ',ha='right',fontsize=5.85)
    a=f.add_axes([.15,.10,.80,.17]);v=d[d.gene=='CHST3'];zz=['OAF','IAF','NP/IAF','NP']
    for j,(dn,co,mk) in enumerate([('young',B,'o'),('aged',R,'D')]):
        m=v[v.donor==dn].groupby(['level','zone']).log2_LFQ.median().unstack().reindex(columns=zz)
        for _,r in m.iterrows():a.plot(np.arange(4),r,c=co,lw=.55,alpha=.44)
        a.plot(np.arange(4),m.median(),c=co,marker=mk,ms=3,lw=1.05,label='16 y'if j==0 else'59 y')
    a.set(xticks=range(4),xticklabels=zz,ylabel='CHST3\nlog2 LFQ');a.legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=5.7)
def apply(p):
    from support_distributions import backgrounds,influence,peptide
    if p.n=='S1':backgrounds(p)
    if p.n=='S2':
        influence(p);p.tiles['d'][0].axes[0].set_xlabel('Spearman ρ · omission range',fontsize=6)
    if p.n=='S7':peptide(p)
    if p.n=='S3':h7(p)
    if p.n=='S4':
        a=p.tiles['b'][0].axes[0];a.set_xlabel('Amount (pmol)');a.tick_params(axis='y',labelsize=5.6)
        a=p.tiles['c'][0].axes[0];a.set_xlabel('Class total (% WT)');a.legend(ncol=2,loc='lower center',bbox_to_anchor=(.52,1),fontsize=5.5)
    if p.n=='S5':
        coverage(p);a=p.tiles['d'][0].axes[0];a.set_xticks(range(6),['3/4','4/5','5/S1']*2,rotation=38,ha='right',rotation_mode='anchor',fontsize=5.7)
        a.set_xlabel('59 y                 16 y',fontsize=6);a.axvline(2.5,c='white',lw=1.7)
    if p.n=='S6':
        for k in ['c','d']:
            a=p.tiles[k][0].axes[0];a.tick_params(labelsize=5.65)
