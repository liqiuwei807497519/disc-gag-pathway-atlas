"""Shared visual encodings and table exports for the integrated atlas."""
from studio import *
from matplotlib.colors import BoundaryNorm, ListedColormap, SymLogNorm, LinearSegmentedColormap
from details import fresh
INKBLUE='#163555'; OCEAN='#146E86'; AQUA='#11A79A'; HOT='#BC245C'; AMBER='#E6A02C'; MISSING='#DBE0E4'
BAL=LinearSegmentedColormap.from_list('atlas effect',[(0,'#1D3266'),(.19,'#275CA3'),(.36,'#54ADC1'),(.5,'#F7F5EC'),(.65,'#F4BB78'),(.82,'#E76362'),(1,'#9F2159')])
SEA=LinearSegmentedColormap.from_list('atlas levels',[(0,'#F0F6DC'),(.23,'#BCDEB7'),(.44,'#65C9B8'),(.64,'#2699A3'),(.82,'#355D95'),(1,'#38265C')])
TBL=SRC/'Atlas display tables'
def save(name,d):
    TBL.mkdir(exist_ok=True);frame=pd.DataFrame(d).copy()
    if isinstance(frame.columns,pd.MultiIndex):
        frame.columns=[' | '.join(map(str,entry)) for entry in frame.columns]
    frame.to_csv(TBL/(name+'.tsv'),sep='\t',index=True)
def mesh(a,arr,vmin=None,vmax=None,cmap=BAL,norm=None):
    arr=np.asarray(arr,float);pal=cmap.copy();pal.set_bad(MISSING)
    kw={'norm':norm} if norm is not None else {'vmin':vmin,'vmax':vmax}
    n,m=arr.shape
    im=a.pcolormesh(np.arange(m+1)-.5,np.arange(n+1)-.5,np.ma.masked_invalid(arr),shading='flat',edgecolors='none',linewidth=0,antialiased=False,cmap=pal,**kw)
    a.set(xlim=(-.5,m-.5),ylim=(n-.5,-.5),xticks=[],yticks=[]);a.tick_params(length=0,pad=1)
    for sp in a.spines.values():sp.set_visible(False)
    return im
def scalebar(fig,im,rect,ticks,label=None,labels=None):
    c=fig.colorbar(im,cax=fig.add_axes(rect),orientation='horizontal',ticks=ticks)
    c.outline.set_visible(False);c.ax.tick_params(labelsize=5.65,length=.8,pad=.65)
    if labels:c.ax.set_xticklabels(labels)
    if label:c.set_label(label,fontsize=5.85,labelpad=.5)
    return c
def ordered_sites():
    s=t('Workbook Human anatomical samples').set_index('run')
    pat=[('OAF',z)for z in ['Left','Anterior','Posterior','Right']]+[('IAF',z)for z in ['Left','Right']]+[('NP/IAF',z)for z in ['Left','Anterior','Posterior','Right']]+[('NP','central')]
    keys=s.reset_index().set_index(['donor','level','zone','direction'])
    runs=[keys.at[(dn,lv,zn,dr),'run'] for dn in ['young','aged'] for lv in ['L3/4','L4/5','L5/S1'] for zn,dr in pat];assert len(set(runs))==66
    return s.loc[runs]
def boundaries66(a,nrows):
    for i in range(1,6):a.axvline(11*i-.5,c='white',lw=1.15 if i==3 else .48)
def site_strip(fig,rect,sites):
    c={'OAF':'#577591','IAF':'#F0B861','NP/IAF':'#82CBBC','NP':'#087F85'}
    ax=fig.add_axes(rect);ax.imshow(np.array([mpl.colors.to_rgb(c[v])for v in sites.zone])[None,:,:],aspect='auto',interpolation='nearest');ax.axis('off')
def cohort_ticks(a,labels,axis='y',size=5.65):
    if axis=='y':a.set_yticks(range(len(labels)),labels,fontsize=size)
    else:a.set_xticks(range(len(labels)),labels,fontsize=size)

