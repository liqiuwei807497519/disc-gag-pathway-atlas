"""Native panel generation and binding of each new comparison to its displayed numbers."""
from atlas_ink import *
from scipy.stats import spearmanr,rankdata
from matplotlib.ticker import MaxNLocator
from functools import lru_cache
PANEL_DATA=SRC/'Panel data';PANEL_DATA.mkdir(exist_ok=True)
@lru_cache(None)
def ext(name):return pd.read_csv(SRC/'Expanded inputs'/(name+'.tsv.gz'),sep='\t',na_values=['NE'])
def panel(page,key,values,legend,source):
    frame=pd.DataFrame(values).copy()
    assert not frame.empty,(page.n,key,'empty source')
    if isinstance(frame.columns,pd.MultiIndex):frame.columns=[' / '.join(map(str,x)) for x in frame.columns]
    tag=f'Figure {page.n}{key}'
    frame.to_csv(PANEL_DATA/(tag+'.tsv'),sep='\t',index=True)
    (PANEL_DATA/(tag+'.json')).write_text(json.dumps({'figure':str(page.n),'letter':key,'question':NAMES[page.n][ord(key)-97],'legend':legend,'source':source,'rows':len(frame)},ensure_ascii=False,indent=2),encoding='utf8')
    return page.axis(key)
def short(s):
    return str(s).replace('GSE','G').replace('PRJCA','P').replace('CNP','C').replace('High-middle SDI','High-mid').replace('Low-middle SDI','Low-mid').replace(' SDI','').replace('H7-','')
def matplot(a,m,unit,lim=None,cmap=BAL,rotate=40):
    m=pd.DataFrame(m);v=m.to_numpy(float);finite=v[np.isfinite(v)];assert len(finite)
    if lim is None:lim=(-max(abs(finite)),max(abs(finite)))if finite.min()<0 else(0,max(finite))
    lo,hi=lim
    if hi<=lo:hi=lo+1
    cm=cmap.copy();cm.set_bad(MISSING);im=a.imshow(v,cmap=cm,vmin=lo,vmax=hi,aspect='auto',interpolation='nearest')
    a.set_xticks(range(m.shape[1]),[short(c) for c in m.columns],rotation=rotate,ha='right' if rotate else 'center',rotation_mode='anchor',fontsize=5.6);a.set_yticks(range(len(m)),[short(x)for x in m.index],fontsize=5.6);clean(a)
    cb=a.figure.colorbar(im,ax=a,orientation='horizontal',fraction=.072,pad=.055,shrink=.66,aspect=35,ticks=[lo,0,hi]if lo<0<hi else[lo,hi])
    cb.outline.set_visible(False);cb.ax.tick_params(length=.8,pad=.25,labelsize=5.6);cb.set_label(unit,fontsize=5.6,labelpad=.3);return im
def paired(a,m,unit,colors=(B,HOT),log=False):
    m=pd.DataFrame(m);ind=np.arange(len(m));u=m.iloc[:,0].to_numpy(float);v=m.iloc[:,1].to_numpy(float);valid=np.isfinite(u)&np.isfinite(v)
    a.hlines(ind[valid],u[valid],v[valid],color='#ABBBC0',lw=1.0)
    a.scatter(u,ind-.07,s=15,c=colors[0],ec='white',lw=.3,label=short(m.columns[0]),zorder=3)
    a.scatter(v,ind+.07,s=14,c=colors[1],marker='D',ec='white',lw=.3,label=short(m.columns[1]),zorder=3)
    if log:a.set_xscale('log')
    a.set_yticks(ind,[short(g)for g in m.index],fontsize=5.65);a.invert_yaxis();a.set_xlabel(unit);minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.50,.99),fontsize=5.5)
def stick(a,s,unit,zero=0,colors=None):
    s=pd.Series(s);valid=s.dropna();ix=np.arange(len(valid));col=colors or [HOT if v>=zero else OCEAN for v in valid]
    a.hlines(ix,np.minimum(zero,valid),np.maximum(zero,valid),color=col,lw=1.3);a.scatter(valid,ix,c=col,s=13,ec='white',lw=.3,zorder=3);a.axvline(zero,color=G,ls=':',lw=.55);a.set_yticks(ix,[short(x) for x in valid.index],fontsize=5.6);a.invert_yaxis();a.set_xlabel(unit)
def lines(a,m,ylab,xlab,markers=True):
    m=pd.DataFrame(m)
    for j,k in enumerate(m.columns):a.plot(m.index,m[k],marker=['o','D','s','^'][j%4]if markers else None,ms=2.7,lw=1.05,color=PAL[j%len(PAL)],label=short(k))
    a.set(xlabel=xlab,ylabel=ylab);minileg(a,ncol=min(3,len(m.columns)),fontsize=5.55)
def fmt_cohort(x):return str(x).replace('GSE','G').replace('PRJCA','P').replace('CNP','C')

