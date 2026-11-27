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

from scipy.stats import gaussian_kde
from scipy.ndimage import gaussian_filter
from matplotlib import patheffects
from matplotlib.colors import Normalize

def draw(page):
    from signature import cell_reference
    cell_reference(page)
    raw=t('NP feature counts');a=page.axis('c');x=raw.UMAP1.to_numpy();y=raw.UMAP2.to_numpy();keep=(raw.CHST3.to_numpy()>0)&(raw.ACAN.to_numpy()>0);assert keep.sum()==2670
    a.scatter(x,y,c='#DEE3E6',s=.64,lw=0,alpha=.8,rasterized=True)
    gx=np.linspace(x.min(),x.max(),158);gy=np.linspace(y.min(),y.max(),158);xx,yy=np.meshgrid(gx,gy)
    kde=gaussian_kde(np.vstack([x[keep],y[keep]]),bw_method='scott');field=kde(np.vstack([xx.ravel(),yy.ravel()])).reshape(xx.shape);field/=field.max()
    # Evaluate the intensity only on the observed embedding support.
    from scipy.spatial import cKDTree
    distance=cKDTree(np.c_[x,y]).query(np.c_[xx.ravel(),yy.ravel()])[0].reshape(xx.shape)
    support=distance<=.40
    field=np.ma.masked_where((~support)|(field<.025),field)
    im=a.contourf(xx,yy,field,levels=[.025,.06,.12,.20,.32,.46,.60,.76,.88,1.001],cmap=LinearSegmentedColormap.from_list('cell_density',['#F5E6AE','#F5C64A','#ED8D38','#D64A4C','#9B2960','#532158']),alpha=.95,antialiased=True)
    a.scatter(x[keep],y[keep],c='#76370F',s=.13,alpha=.18,lw=0,rasterized=True)
    a.axis('off');a.set_aspect('equal',adjustable='box');a.set(xlim=(x.min(),x.max()),ylim=(y.min(),y.max()));bar=a.figure.colorbar(im,ax=a,orientation='horizontal',fraction=.065,pad=.065,shrink=.80,aspect=28,ticks=[.06,.32,.60,.88]);bar.ax.set_xticklabels(['0.06','0.32','0.60','0.88']);bar.set_label('Gaussian density / maximum',fontsize=6.5);bar.outline.set_visible(False)
    a=page.axis('d');d=t('Workbook RNA donor inputs').query("source=='GSE153066'");gs=['CHST3','ACAN','COL2A1']
    for i,gene in enumerate(gs):
        for j,(prefix,col,mk) in enumerate([('CTL','#8394A4','o'),('IDD',RED,'D')]):
            z=d[(d.gene==gene)&d.donor.str.startswith(prefix)].sort_values('donor');pos=i+(j-.5)*.36
            a.boxplot(z.expression,positions=[pos],widths=.27,showfliers=False,patch_artist=True,boxprops={'fc':col,'ec':col,'alpha':.21,'lw':.7},medianprops={'color':INK,'lw':.7},capprops={'color':col,'lw':.6},whiskerprops={'color':col,'lw':.6})
            a.scatter(pos+np.linspace(-.095,.095,len(z)),z.expression,s=14,c=col,marker=mk,edgecolor='white',lw=.45,label=['Control','Degenerated'][j] if i==0 else None,zorder=4)
    a.set(xticks=range(3),xticklabels=gs,ylabel='Source log expression');legend(a,ncol=2,fontsize=6.0)
    a=page.axis('e');sub=t('Human donor correlations').query("endpoint=='ACAN'").set_index('cohort');order=['GSE165722','GSE153066','GSE244889','GSE230809']
    for i,name in enumerate(order):
        z=sub.loc[name];lo,hi=np.tanh(np.arctanh(z.spearman_r)+np.array([-1,1])*1.96/np.sqrt(z.n_donors-3));a.hlines(i,lo,hi,color=BLUE,lw=1);a.scatter(z.spearman_r,i,marker='s',c=TEAL,s=19)
    z=t('Rank correlation sensitivity').query("gene=='CHST3' and endpoint=='ACAN'").iloc[0];a.axhspan(3.57,4.43,color='#FCECE7',zorder=0);a.fill([z.pointwise_lo,z.rho,z.pointwise_hi,z.rho],[4,3.72,4,4.28],color=RED);a.annotate('0.68',(.68,4),xytext=(0,4),textcoords='offset points',ha='center',fontsize=6.1,color=RED)
    a.axvline(0,color=GRAY,ls=':',lw=.6);a.set(yticks=range(5),yticklabels=[k[3:] for k in order]+['Pooled'],ylim=(4.55,-.55),xlim=(-1,1.05),xticks=[-1,0,1],xlabel='Spearman ρ  [95% interval]')
    a=page.axis('f');d=t('Workbook RNA donor inputs');bands=t('Donor rank bands')
    for co,col,mk in [('GSE153066',TEAL,'o'),('GSE70362',RED,'D')]:
        w=d[d.source==co].pivot(index='donor',columns='gene',values='expression')[['CHST3','ACAN']].rank(pct=True);n=len(w);v=bands[bands.source==co]
        a.fill_between(v.x/n,v.lower/n,v.upper/n,color=col,alpha=.16,lw=0);a.plot(v.x/n,v.fit/n,c=col,lw=1)
        a.scatter(w.CHST3,w.ACAN,c=col,s=14,marker=mk,ec='white',lw=.35,label=co[3:]+'  ρ = '+format(sub.at[co,'spearman_r'],'.3f'))
    a.set(xlabel='CHST3 rank / cohort size',ylabel='ACAN rank / cohort size');legend(a,fontsize=6.0)