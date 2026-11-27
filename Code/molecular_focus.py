"""Render the evidence within each callout at its new size."""
from studio import *
from details import fresh
def tissue_contrast(p):
    f=fresh(p,'d',True);raw=t('Gurr regional amounts').query("level=='L2/3'").set_index('region').loc[['AF','NP']]
    assert list(raw.index)==['AF','NP']
    products=[('Mono-6S','cs6_nmol_mg',C),('Mono-4S','cs4_nmol_mg',R)]
    for j,(name,col,color) in enumerate(products):
        a=f.add_axes([.20,.768-j*.172,.71,.105]);a.spines[:].set_visible(False);a.tick_params(length=0);a.set(xticks=[],yticks=[],xlim=(0,300),ylim=(-1,1))
        af,np_=raw.loc['AF',col],raw.loc['NP',col]
        a.hlines(0,af,np_,color=color,lw=1.6);a.scatter(af,0,s=25,fc='white',ec=color,lw=.9,zorder=3);a.scatter(np_,0,s=27,c=color,zorder=3)
        a.annotate(f'{af:.1f}',(af,0),xytext=(0,-6),textcoords='offset points',ha='center',va='top',fontsize=6.15)
        a.annotate(f'{np_:.1f}',(np_,0),xytext=(1,4),textcoords='offset points',ha='center',va='bottom',fontsize=6.15,color=color,weight='bold')
        f.text(.055,.818-j*.172,name,color=color,va='center',weight='bold',fontsize=7)
    f.text(.075,.930,'L2/3',weight='bold',fontsize=9.6,color=INK)
    f.text(.32,.936,'○ AF     ● NP     ·     nmol/mg dry tissue',fontsize=6.65,color=G)
    fold=np.array([raw.loc['NP',c]/raw.loc['AF',c]for _,c,_ in products]);ratio=fold[0]/fold[1]
    ax=f.add_axes([.20,.17,.71,.300])
    for i,(v,col) in enumerate(zip([*fold,ratio],[C,R,INK])):
        y=2-i;log=np.log2(v);ax.plot([0,log],[y,y],c=col,lw=3.7,solid_capstyle='butt')
        ax.scatter(log,y,c=col,marker='D',s=23,zorder=3,ec='white',lw=.3)
        ax.annotate(f'{v:.2f}×',(log,y),xytext=(4 if v>1 else -4,0),textcoords='offset points',ha='left' if v>1 else 'right',va='center',color=col,fontsize=8,weight='bold')
    ax.axvline(0,c=G,lw=.7,ls=':');ax.set(xlim=(-2.24,3.68),ylim=(-.42,2.44),yticks=[2,1,0],yticklabels=['6S','4S','6S:4S'],xticks=[-1,0,1,2,3],xticklabels=['0.5','1','2','4','8'],xlabel='NP / AF (fold, log scale)')
    f.text(.54,.030,f'{fold[0]:.2f} ÷ {fold[1]:.2f} = {ratio:.2f}',ha='center',weight='bold',color=INK,fontsize=9)
def apply(p):
    if p.n==6:tissue_contrast(p)
    if p.n==7:
        a=p.tiles['d'][0].axes[0];a.set_xticks(range(3),['HeLa\nKD','OE1','OE2'],fontsize=5.7);a.set_xlabel('FAM20C KD / C6ST-1 OE',fontsize=5.65);a.legend(ncol=3,loc='lower center',bbox_to_anchor=(.5,1.0),fontsize=5.55,handlelength=.8,columnspacing=.45)
        for key in ['e','f']:
            a=p.tiles[key][0].axes[0]
            a.legend(ncol=1,loc='lower center',bbox_to_anchor=(.53,1.0),fontsize=5.55,labelspacing=.05,borderpad=.1,handlelength=1)
            for tx in a.texts:
                if tx.get_text().startswith('At 50'):tx.set_text(tx.get_text().split(': ')[-1]+' at 50 µM');tx.set_position((.97,.12));tx.set_fontsize(5.6)
    if p.n==8:
        # The satellite uses all six measured preparations at native abundance.
        a=p.tiles['f'][0].axes[0]
        a.text(.94,.02,'1 loading event',transform=a.transAxes,ha='right',fontsize=5.65,color=G)

