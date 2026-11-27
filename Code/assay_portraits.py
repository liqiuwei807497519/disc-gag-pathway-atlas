"""Assay-specific displays for censored family measurements and human matrix binding."""
from atlas_forms import *

def family(p):
    df=t('van Roij matched readouts')
    order=['Father','Mother','Sibling 1','Sibling 2']
    m=df[df.assay.eq('Fibroblast activity')].set_index('member').loc[order]
    f=panel(p,'a',m,'Published fibroblast activities at the 4- and 6-positions in the two parents and two affected siblings. The horizontal scale is logarithmic. An open left-pointing triangle marks a strict upper limit; the value below that limit was unobserved. Units are pmol per mg protein per hour.')
    a=layer(f,[.24,.31,.71,.52]);ys=np.arange(len(m));a.set_xscale('log')
    for i,r in enumerate(m.itertuples()):
        a.plot([r.six if pd.notna(r.six) else r.upper_limit,r.four],[i,i],color=NEUTRAL,lw=1.7)
        a.scatter(r.four,i,s=19,c=RED,marker='s')
        if pd.notna(r.six):a.scatter(r.six,i,c=TEAL,s=24)
        else:a.scatter(r.upper_limit,i,fc='white',ec=TEAL,marker='<',s=30,lw=1)
    a.set(xlim=(.04,125),ylim=(3.6,-.6),yticks=ys,yticklabels=['Father','Mother','Sib 1','Sib 2'],xticks=[.1,1,10,100],xticklabels=['0.1','1','10','100'],xlabel='Activity (pmol/mg/h)');a.tick_params(labelsize=5.6)
    txt(f,.28,.89,'6-position',color=TEAL,weight='bold');txt(f,.61,.89,'4-position',color=RED,weight='bold')
    m=df[df.assay.eq('Fibroblast product')].set_index('member').loc[order];f=panel(p,'b',m,'Positional fibroblast products from the same family, in pmol/mg protein. The two-column fingerprint preserves the reported 4S and 6S amounts. Colour encodes log10 amount across numerical entries and hatched squares retain the reported 6S upper limits.')
    v=m[['four','six']];vv=np.log10(v);a=layer(f,[.25,.21,.53,.62]);im=cells(a,vv,['4S','6S'],['Father','Mother','Sib 1','Sib 2'],(0,5),SEA)
    for i,r in enumerate(m.itertuples()):
        for j,x in enumerate([r.four,r.six]):
            if pd.notna(x):a.text(j,i,f'{x:,.0f}',ha='center',va='center',fontsize=5.6,color='white' if np.log10(x)>2.7 else INK)
            else:
                a.add_patch(mpl.patches.Rectangle((j-.48,i-.48),.96,.96,fc='white',ec='#A8B6BB',lw=.35,hatch='//'));a.text(j,i,f'<{r.upper_limit:g}',ha='center',va='center',fontsize=5.6,bbox=dict(fc='white',ec='none',pad=.1))
    txt(f,.30,.89,'pmol/mg protein',fontsize=5.8);c=f.colorbar(im,cax=layer(f,[.83,.32,.035,.38]),ticks=[0,2,4]);c.ax.tick_params(labelsize=5.6);txt(f,.795,.74,'log₁₀',fontsize=5.6)
def urine(p):
    m=t('Family positional ratios').query("assay=='Urine product'").set_index('member')
    f=panel(p,'j',m,'Urinary 4S and 6S amounts, normalized to creatinine, for four members of the CHST3-deficient family. The diagonal denotes equal product amounts. Labels distinguish direct family measurements.')
    a=layer(f,[.23,.31,.70,.52]);symbols=['o','D','s','^']
    xx=np.log10(m.four);yy=np.log10(m.six);lines=np.linspace(0,2.4)
    a.fill_between(lines,lines,2.4,color='#F6E7EA');a.fill_between(lines,0,lines,color='#E8F1F2');a.plot(lines,lines,lw=.6,color=G)
    for j,(who,z)in enumerate(m.iterrows()):
        x=np.log10(z.four);y=np.log10(z.six);co=TEAL if j<2 else RED;a.scatter(x,y,c=co,s=20,marker=symbols[j]);a.annotate(who.replace('Sibling ','S'),(x,y),xytext=(-3 if x>1.8 else 3,2),ha='right' if x>1.8 else 'left',textcoords='offset points',fontsize=5.6)
    a.set(xlim=(0,2.4),ylim=(-.1,2.4),xticks=[0,1,2],yticks=[0,1,2],xlabel='4S · log₁₀ pmol/mg Cr',ylabel='6S · log₁₀')
def ligands(p):
    m=old(9,'d');f=panel(p,'d',m,'Each symbol is one distinct ligand–protein pair. Filled circles denote direct interactions, triangles physical associations and hollow circles other experimental records. Groups represent the five MatrixDB ligand classes.')
    a=layer(f,[.07,.06,.89,.69]);bare(a);xs=0
    for name,rr in m.iterrows():
        n=int(rr.sum());k=0
        for mode,nn in rr.items():
            for j in range(int(nn)):
                a.scatter(xs+k//2,k%2,s=12,marker='^' if mode=='physical association' else 'o',fc=BLUE if mode!='other experimental' else 'white',ec=BLUE,lw=.5);k+=1
        mid=xs+(np.ceil(n/2)-1)/2;a.text(mid,1.8,f'{name}  {n}',ha='center',fontsize=5.65,color=INKBLUE,weight='bold');xs+=np.ceil(n/2)+1.7
    a.set(xlim=(-1.3,xs),ylim=(-.5,2.5))
    m=old(9,'h');f=panel(p,'h',m,'Purified SPAM1 hydrolysis at pH 5.5 relative to hyaluronan set to 1. Each substrate is marked on a common radial reference scale. The grey ring gives the HA rate; the substrate glyph gives the reported relative rate.')
    a=layer(f,[.11,.15,.78,.72]);bare(a);zs=m.iloc[:,0];angles=np.pi/2-np.arange(4)*np.pi/2;mx=max(zs.max(),1)
    for u in [1,mx]:
        phi=np.linspace(0,2*np.pi,180);a.plot(u*np.cos(phi),u*np.sin(phi),color='#B7C7CB',lw=.8,ls='-' if u==1 else ':')
    for j,((nm,val),ang)in enumerate(zip(zs.items(),angles)):
        x,y=np.cos(ang),np.sin(ang);a.plot([0,mx*x],[0,mx*y],color=NEUTRAL,lw=.6);a.plot([0,x*val],[0,y*val],color=PALETTE[j],lw=2.4);a.scatter(x*val,y*val,c=PALETTE[j],s=24,edgecolor='white',lw=.5);a.text(x*mx*1.28,y*mx*1.22,f'{nm}\n{val:g}',ha='center',va='center',fontsize=5.65)
    a.set_aspect('equal');a.set(xlim=(-mx*1.65,mx*1.65),ylim=(-mx*1.55,mx*1.55));txt(f,.17,.07,'Reference ring · HA = 1',fontsize=5.6)

