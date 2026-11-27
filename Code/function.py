"""Production adaptation of the author-supplied replot_fig5_functional.py. Uses archived measurements."""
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

import matplotlib.patches as mpatches
from matplotlib.path import Path as MplPath
def mm_curve(s, vmax, km):
    return vmax * s / (km + s)

def draw(page):
    fam=t('van Roij matched readouts');order=['Father','Mother','Sibling 1','Sibling 2']
    for j,(assay,unit) in enumerate([('Fibroblast activity','pmol / mg protein / h'),('Fibroblast product','pmol / mg protein')]):
        a=page.axis('ab'[j]);d=fam[fam.assay==assay].set_index('member').loc[order]
        baseline=.03 if j==0 else .30
        for i,(_,r) in enumerate(d.iterrows()):
            a.bar(i+.16,r.four-baseline,bottom=baseline,width=.29,color=RED,alpha=.84,edgecolor='white',lw=.5,label='4-position' if i==0 else None,zorder=2)
            a.scatter(i+.16,r.four,marker='s',c=RED,s=18,ec='white',lw=.4,zorder=4)
            if np.isfinite(r.six):
                a.bar(i-.16,r.six-baseline,bottom=baseline,width=.29,color=TEAL,alpha=.85,edgecolor='white',lw=.5,label='6-position' if i==0 else None,zorder=2)
                a.scatter(i-.16,r.six,c=TEAL,s=20,ec='white',lw=.4,zorder=4)
            else:
                lim=r.upper_limit
                a.scatter(i-.16,lim,marker='v',facecolor='white',edgecolor=TEAL,lw=.95,s=35,zorder=4)
                a.annotate('',xy=(i-.16,lim*.46),xytext=(i-.16,lim*.85),arrowprops={'arrowstyle':'-|>','color':TEAL,'lw':1.05})
        a.axvspan(1.52,3.5,fc='#F2F6F9',zorder=-2);a.set(yscale='log',ylim=(baseline,380) if j==0 else (baseline,29000),xticks=range(4),xticklabels=['Father','Mother','Sib 1','Sib 2'],ylabel=unit)
        a.text(2.56,3.1 if j==0 else 10,'ND <0.1' if j==0 else 'ND <1',ha='center',color=RED,weight='bold',fontsize=6.8)
        a.legend(loc='upper left',ncol=2,fontsize=6.1,handlelength=.8,columnspacing=.65,bbox_to_anchor=(0,1.0))
    from signature import gagome
    gagome(page)
    a=page.axis('d')
    d=t('Koike product comparisons').set_index('condition').loc[['FAM20C KD','C6ST-1 OE#1','C6ST-1 OE#2']]
    for j,(key,col,mk) in enumerate([('mono6S',TEAL,'o'),('mono4S',RED,'s'),('ratio_of_mean_amounts',GOLD,'D')]):
        a.bar(np.arange(3)+(j-1)*.23,d[key+'_pct_change_vs_mock'],color=col,width=.215,edgecolor='white',lw=.35,label=['6S','4S','6S:4S'][j])
    a.axhline(0,c=GRAY,ls=':',lw=.7);a.set(xticks=range(3),xticklabels=['FAM20C KD\nHeLa','C6ST-1 OE 1\nMC3T3-E1','C6ST-1 OE 2\nMC3T3-E1'],ylabel='Change from matched mock (%)');legend(a,ncol=2,fontsize=5.7)
    d=t('Acceptor means');fit=t('Acceptor fits')
    for j,e in enumerate(['B3GALT6','B3GAT3']):
        a=page.axis('ef'[j])
        for state,col,mk,lab in [('phosphorylated',TEAL,'o','2-O-phosphate'),('unphosphorylated',GRAY,'D','Unmodified')]:
            v=d[(d.enzyme==e)&(d.condition==state)];s=fit[(fit.enzyme==e)&(fit.state==state)].iloc[0];xx=np.linspace(0,50,220);a.plot(xx,mm_curve(xx,s.apparent_Vmax,s.apparent_Km_uM),c=col,lw=1.8);a.scatter(v.concentration_uM,v.rate,c=col,marker=mk,s=18,label=lab)
        end=d[(d.enzyme==e)&(d.concentration_uM==50)].set_index('condition').rate
        a.text(.97,.15 if j==0 else .03,f"At 50 µM: {end.phosphorylated/end.unphosphorylated:.1f}×",ha='right',transform=a.transAxes,weight='bold',color=BLUE,fontsize=6.7,bbox=dict(fc='white',ec='none',pad=.2))
        a.set(xlabel='Acceptor (µM)',ylabel='Rate (nmol / min / mg)');legend(a,fontsize=5.6)
    a=page.axis('g')
    z=t('Fibroblast CS chemistry').query("composition_bin in ['Total','mono6S']")
    for i,who in enumerate(['Control 1','Control 2','Case 1','Case 2']):
        w=z[z['sample']==who].set_index('composition_bin').amount_pmol_per_mg
        a.hlines(i,w.mono6S,w.Total,color='#BFCAC6',lw=1.45)
        a.scatter(w.mono6S,i,c=TEAL,s=21,label='Mono-6S' if i==0 else None);a.scatter(w.Total,i,c=GRAY,marker='D',s=22,label='Total CS' if i==0 else None)
    a.axhspan(1.55,3.45,fc='#FFF2E8',zorder=-2);a.set(xscale='log',yticks=range(4),yticklabels=['Control 1','Control 2','Case 1','Case 2'],xlabel='pmol / mg protein');legend(a,ncol=2,fontsize=6.5)

