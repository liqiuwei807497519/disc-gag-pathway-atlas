from studio import *
from matplotlib.patches import Rectangle
from matplotlib.colors import TwoSlopeNorm
from scipy.cluster.hierarchy import linkage,dendrogram
from scipy.ndimage import gaussian_filter
TEAL=C; RED=R; BLUE=B; GRAY=G; GOLD=Y
legend=minileg
def cb(fig,a,im,label=''):
    c=a.figure.colorbar(im,ax=a,orientation='horizontal',fraction=.07,shrink=.72,aspect=27,pad=.035)
    c.set_label(label,fontsize=6.0,labelpad=.4);c.ax.tick_params(labelsize=5.8);c.outline.set_visible(False)
remove_frame=clean

from chemistry_art import chemical_panel
def draw(page):
    a=page.axis('a');chemical_panel(a)
    d=t('Gurr regional amounts');labs=list(d.level.drop_duplicates());focus=labs.index('L2/3')
    for j,(k,col,name) in enumerate([('cs6_nmol_mg',TEAL,'6-sulfated chondroitin'),('cs4_nmol_mg',RED,'4-sulfated chondroitin')]):
        a=page.axis('bc'[j]);a.axvspan(focus-.34,focus+.34,fc='#FFEDBA',ec='none')
        for reg,mk,color in [('NP','o',col),('AF','D','#9FA8A6')]:
            v=d[d.region==reg].set_index('level').loc[labs,k];a.plot(range(9),v,c=color,marker=mk,ms=3.8,lw=1.25,label=reg)
        np_values=d[d.region=='NP'].set_index('level').loc[labs,k].to_numpy()
        af_values=d[d.region=='AF'].set_index('level').loc[labs,k].to_numpy()
        a.fill_between(range(9),np_values,af_values,where=np.isfinite(np_values)&np.isfinite(af_values),color=col,alpha=.12,lw=0)
        a.text(focus,.985,'L2/3',ha='center',va='top',transform=a.get_xaxis_transform(),color='#8E6100',weight='bold',fontsize=6.8)
        a.set(xticks=range(9),xticklabels=labs,ylabel='nmol / mg dry tissue');a.tick_params(axis='x',rotation=40);legend(a,ncol=2)
    a=page.axis('d')
    z=t('Gurr matched levels').set_index('level').loc['L2/3'];vs=[z.cs6_nmol_mg_NP_over_AF,z.cs4_nmol_mg_NP_over_AF,z.cs6_cs4_NP_over_AF]
    for i,(v,col) in enumerate(zip(vs,[TEAL,RED,INK])):
        a.barh(i,np.log2(v),color=col,height=.50);a.text(np.log2(v)+(.08 if v>1 else -.08),i,f'{v:.2f}×',ha='left' if v>1 else 'right',va='center',fontsize=7.1,weight='bold',color=col)
    a.text(.99,.99,'4S rises more than 6S',color='#88582B',fontsize=6.4,ha='right',va='top',transform=a.transAxes);a.axvline(0,lw=.8,c=INK);a.set(yticks=range(3),yticklabels=['6S amount','4S amount','6S:4S'],ylim=(2.55,-.6),xlim=(-2.45,4.18),xticks=[-1,0,1,2,3],xticklabels=['0.5','1','2','4','8'],xlabel='NP / AF (fold, log scale)')
    a=page.axis('e');q=t('Human disc regional ratios').query("included_in_figure==True")
    for i,st in enumerate(['Middle','Older','Juvenile','Mature']):
        v=q[q.stratum==st].set_index('region').ratio_6S_to_4S;a.hlines(i,v.min(),v.max(),color='#BEC7C4',lw=1.4)
        for reg,x in v.items():
            col,mk,dy={'NP':(TEAL,'o',0),'Anterior AF':('#8C9B99','<',-.11),'Posterior AF':('#8C9B99','>',.11),'AF':(GRAY,'D',.08)}[reg]
            a.scatter(x,i+dy,c=col,marker=mk,s=24,label=reg if i==0 or (i==2 and reg=='AF')else None)
    a.axvline(1,c='#95A2AC',ls=':',lw=.7);a.set(yticks=range(4),yticklabels=['Martins · middle','Martins · older','Liu · juvenile','Liu · mature'],ylim=(3.6,-.6),xlabel='Mono-6S / mono-4S')
    a.legend(loc='upper center',bbox_to_anchor=(.54,-.18),ncol=2,fontsize=5.8)