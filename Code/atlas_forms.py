"""Drawing primitives for the disc matrix plates; numerical values retain source units."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib as mpl
from matplotlib.patches import PathPatch, Polygon, Ellipse
from matplotlib.path import Path as MPath
from matplotlib.collections import LineCollection
from atlas_ink import (SRC, BAL, SEA, HOT, OCEAN, AMBER, MISSING, INKBLUE, ordered_sites,
                       mesh, scalebar, site_strip, boundaries66)
from studio import t, C, R, B, G, INK, PAL, plt
from details import fresh, value
from expanded_tools import ext

VERSION = SRC/'Redrawn panels'
VERSION.mkdir(exist_ok=True)
BLUE='#2467A1'; TEAL='#008F87'; RED='#C9265C'; GOLD='#D99319'
NEUTRAL='#CFD9DE'; PURPLE='#6355A5'; PALETTE=[TEAL,RED,BLUE,GOLD,PURPLE,'#69808E','#BF6853']
def panel(p,k,frame,caption):
    frame=pd.DataFrame(frame).copy()
    if isinstance(frame.columns,pd.MultiIndex):
        frame.columns=[' | '.join(map(str,key)) for key in frame.columns]
    assert not frame.empty
    tag=f'Figure {p.n}{k}'
    frame.to_csv(VERSION/(tag+'.tsv'),sep='\t',index=True)
    (VERSION/(tag+'.json')).write_text(json.dumps(dict(figure=str(p.n),letter=k,legend=caption,rows=len(frame)),ensure_ascii=False),encoding='utf8')
    return fresh(p,k,True)
def layer(fig,box):
    return fig.add_axes(box)
def bare(ax):
    ax.set_axis_off()
def txt(fig,x,y,s,**kw):
    fig.text(x,y,s,fontsize=kw.pop('fontsize',6),color=kw.pop('color',INK),**kw)
def curve(ax,start,c1,c2,end,**kw):
    path=MPath([start,c1,c2,end],[MPath.MOVETO,MPath.CURVE4,MPath.CURVE4,MPath.CURVE4])
    ax.add_patch(PathPatch(path,fill=False,**kw))
def old(n,k,added=False):
    folder='Panel data' if added else 'Panel values'
    return pd.read_csv(SRC/folder/f'Figure {n}{k}.tsv',sep='\t',index_col=0,na_values=['NE'])
def cells(ax,m,xlabs=None,ylabs=None,limits=(-1,1),cmap=BAL):
    im=mesh(ax,m,*limits,cmap=cmap)
    if xlabs is not None:ax.set_xticks(range(len(xlabs)),xlabs,fontsize=5.6)
    if ylabs is not None:ax.set_yticks(range(len(ylabs)),ylabs,fontsize=5.6)
    return im
def tissue_short(s):
    return {'low_grade':'Low','high_grade':'High','synovium':'Syn.','fat_pad':'Fat'}.get(str(s),str(s))
def anatomy(ax,vals,coords,norm):
    # Eleven categorical positions. No interpolation between measured sites.
    for w,h in [(2.12,1.35),(1.56,.94),(.87,.53)]:
        ax.add_patch(Ellipse((0,0),w,h,facecolor='#F7F9F8',edgecolor='#A1B6BB',lw=.56))
    for (xx,yy),val in zip(coords,vals):
        ok=np.isfinite(val)
        ax.scatter(xx,yy,s=12,marker='o' if ok else 'x',color=BAL(norm(val)) if ok else G,
                   edgecolors='none' if ok else None,linewidths=.65,zorder=3)
    ax.set(xlim=(-1.14,1.14),ylim=(-.78,.78));bare(ax)
def position_keys():
    return {('OAF','Left'):(-.94,0),('OAF','Right'):(.94,0),('OAF','Anterior'):(0,.59),
            ('OAF','Posterior'):(0,-.59),('IAF','Left'):(-.66,0),('IAF','Right'):(.66,0),
            ('NP/IAF','Left'):(-.36,0),('NP/IAF','Right'):(.36,0),('NP/IAF','Anterior'):(0,.23),
            ('NP/IAF','Posterior'):(0,-.23),('NP','central'):(0,0)}
def source_matrix(p,k,m,cap,xshort,cbname,limits=(-2,2),cmap=BAL,rotate=0):
    f=panel(p,k,m,cap);a=layer(f,[.22,.26,.72,.64]);im=cells(a,m,xshort,list(m.index),limits,cmap)
    if rotate:plt.setp(a.get_xticklabels(),rotation=rotate,ha='right',rotation_mode='anchor')
    scalebar(f,im,[.38,.105,.38,.033],[limits[0],limits[1]],cbname)
    return f
def norm_key(f,box,lo,hi,cmap,name):
    scalebar(f,mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(lo,hi),cmap=cmap),box,[lo,hi],name)

