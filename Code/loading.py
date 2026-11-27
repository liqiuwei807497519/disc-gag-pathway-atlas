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

from scipy.cluster.hierarchy import linkage,dendrogram
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
from matplotlib.colors import TwoSlopeNorm
def draw(page):
    rat=t('Rat screen');a=page.axis('b')
    y=-np.log10(rat.p_value);sig=rat.q_value<.05
    a.scatter(rat.logFC,y,c=np.where(sig,np.where(rat.logFC>0,RED,TEAL),'#D5DBE0'),s=3.8,lw=0,alpha=.83,rasterized=True)
    cutoff=rat.loc[sig,'p_value'].max();assert np.array_equal((rat.p_value<=cutoff).to_numpy(),sig.to_numpy())
    a.axhline(-np.log10(cutoff),c='#A36F76',ls=(0,(3,3)),lw=.7);a.text(.025,-np.log10(cutoff)+.12,'BH q < 0.05',transform=a.get_yaxis_transform(),color='#965D65',fontsize=6)
    for xx in [-.3,.3]:a.axvline(xx,c='#A1ACB6',ls=':',lw=.55)
    for gene,off in [('SMAD3',(4,9)),('COL2A1',(-10,12)),('B3GAT3',(-5,-15)),('B3GALT6',(5,-10))]:
        row=rat[rat.rat_symbol.str.upper()==gene].iloc[0];x,y=row.logFC,-np.log10(row.p_value);a.scatter(x,y,c=RED if x>0 else TEAL,edgecolor=INK,lw=.8,s=38)
        a.annotate(gene,(x,y),xytext=off,textcoords='offset points',fontsize=5.9,weight='bold',bbox=dict(fc='white',ec='none',pad=.22,alpha=.83),arrowprops={'arrowstyle':'-','lw':.55,'color':INK})
    a.set(xlabel='Load − control (log2)',ylabel='−log10(nominal P)')
    from signature import pressure_matrix, network
    pressure_matrix(page);network(page)
    a=page.axis('d')
    rank=t('Verified rank of 5912 rat protein groups').sort_values('moderated_t',ascending=False,kind='stable');mem=t('Rat Reactome accession sets');en=t('Rat enrichment')
    for j,(name,col,label)in enumerate([('Glycosaminoglycan metabolism',RED,'GAG metabolism'),('Chondroitin sulfate/dermatan sulfate metabolism',TEAL,'CS / DS metabolism')]):
        z=en[en.name==name].iloc[0];hit=rank.accession.isin(mem.loc[mem.pathway==z.pathway,'accession']).to_numpy();weights=abs(rank.moderated_t.to_numpy())*hit;run=np.cumsum(weights/weights.sum()-(~hit)/(~hit).sum());assert abs(run.min()-z.ES)<.002
        a.fill_between(np.arange(len(run)),0,run,color=col,alpha=.10,lw=0);a.plot(np.arange(len(run)),run,c=col,lw=1.65,label=f'{label}   NES {z.NES:.2f}')
        a.vlines(np.flatnonzero(hit),-.78-j*.12,-.69-j*.12,color=col,lw=.5)
    a.axhline(0,c='#A3ADAA',lw=.5);a.set(xlabel='Rat protein rank by moderated t',ylabel='Enrichment score',ylim=(-.99,.24));legend(a,ncol=1,fontsize=6.0)
