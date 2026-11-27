"""Polar analyte map sharing genotype order with the quantitative fraction heatmap."""
from atlas_forms import *

def draw(p):
    d=t('CHO full matrix').copy();genotypes=list(d.genotype.drop_duplicates());pairs=list(d[['gag_class','analyte']].drop_duplicates().itertuples(index=False,name=None))
    m=d.pivot(index=['gag_class','analyte'],columns='genotype',values='value').reindex(index=pd.MultiIndex.from_tuples(pairs),columns=genotypes)
    assert m.shape==(17,41)
    data=d.assign(sector=d.genotype.map({g:j+1 for j,g in enumerate(genotypes)}),ring=[pairs.index((u,v))+1 for u,v in zip(d.gag_class,d.analyte)])
    f=panel(p,'c',data,'The GAGOme map retains all 697 genotype–analyte entries, including unquantified positions. Its 41 numbered sectors are CHO genotypes and its 17 rings are analytes or class totals, ordered from inside to outside. Rings follow the printed CS/DS and HS analyte keys. The outer band groups genotypes by source pathway. In the inset, each genotype retains its sector number as a row and its CS/DS disaccharide amounts are expressed as a percentage of its own class total. Grey denotes unavailable values. Chst3 KI contained 47.1 pmol mono-6S, or 67.6% of its measured CS/DS total.')
    ax=f.add_axes([.014,.17,.60,.735],projection='polar');ax.set_theta_offset(np.pi/2);ax.set_theta_direction(-1);ax.set_axis_off()
    start=.075;end=2*np.pi-.055;theta=np.linspace(start,end,42);rad=np.linspace(.30,.95,18);cm=SEA.copy();cm.set_bad(MISSING)
    upper=np.ceil(np.nanmax(np.log10(1+m)));ax.pcolormesh(theta,rad,np.ma.masked_invalid(np.log10(1+m)),vmin=0,vmax=upper,cmap=cm,linewidth=.10,edgecolors='white',shading='flat')
    edges=[0,1,7,12,19,27,33,41];colors=[G,GOLD,TEAL,BLUE,PURPLE,'#70A384',RED]
    for a,b,c in zip(edges,edges[1:],colors):
        ax.bar((theta[b]+theta[a])/2,.048,width=theta[b]-theta[a]-.012,bottom=.963,color=c,lw=0)
        ax.plot([theta[a]]*2,[.30,1.01],c='white',lw=.65)
    ax.set_ylim(0,1.2)
    for i in range(41):
        ang=(theta[i]+theta[i+1])/2
        if i%2==0 or genotypes[i]=='Chst3 KI':ax.text(ang,1.115,str(i+1),ha='center',va='center',fontsize=5.6,color=RED if genotypes[i]=='Chst3 KI' else INK)
    ax.text(.5,.525,'41',ha='center',va='center',transform=ax.transAxes,fontsize=14,color=INKBLUE,weight='bold')
    ax.text(.5,.455,'genotypes',ha='center',va='center',transform=ax.transAxes,fontsize=6.4)
    ki=genotypes.index('Chst3 KI');ri=pairs.index(('CS_DS','D0a6'))
    ax.bar((theta[ki]+theta[ki+1])/2,rad[ri+1]-rad[ri],width=theta[ki+1]-theta[ki],bottom=rad[ri],fc='none',ec='#FB194F',lw=1)
    cs=m.loc['CS_DS'].drop(index='Total');share=cs.div(m.loc[('CS_DS','Total')].where(m.loc[('CS_DS','Total')]>0),axis=1)*100
    a=layer(f,[.735,.178,.23,.66]);im=cells(a,share.T,list(share.index),None,(0,100),mpl.colors.LinearSegmentedColormap.from_list('glycan share',['#FFF1D0','#FDA56E','#D04B73','#671D63']))
    a.set_xticklabels(share.index,fontsize=5.6,rotation=50,ha='right',rotation_mode='anchor')
    ids=[0,3,7,11,15,19,23,27,31,ki,40];ids=list(dict.fromkeys(ids));a.set_yticks(ids,[str(i+1)+' '+genotypes[i]for i in ids],fontsize=5.6)
    a.add_patch(mpl.patches.Rectangle((share.index.get_loc('D0a6')-.5,ki-.5),1,1,fill=False,ec=RED,lw=1.35))
    tags=['WT','Linker','CS syn.','HS syn.','CS/DS mod.','HS mod.','KI']
    locations=[(.055,.946),(.147,.946),(.28,.946),(.415,.946),(.055,.913),(.245,.913),(.415,.913)]
    for (kx,ky),label,col in zip(locations,tags,colors):
        txt(f,kx,ky,'■ '+label,color=col,fontsize=5.6,weight='bold')
    txt(f,.625,.925,'Chst3 KI · mono-6S',color=RED,weight='bold',fontsize=7.3)
    txt(f,.64,.864,'47.1 pmol  /  67.6%',weight='bold',fontsize=8.3)
    norm_key(f,[.065,.123,.17,.015],0,upper,SEA,None);txt(f,.24,.114,'log₁₀(1 + pmol)',fontsize=5.6)
    scalebar(f,im,[.78,.072,.15,.014],[0,100]);txt(f,.64,.057,'% CS/DS',fontsize=5.6)
    for idx,cls in enumerate(['CS_DS','HS']):
        codes=[y.replace('Total','Σ')for x,y in pairs if x==cls]
        txt(f,.028,.068-idx*.041,('CS/DS'if idx==0 else 'HS')+'   '+' · '.join(codes),fontsize=5.6,color=INKBLUE)

