"""Schematic Haworth views of a beta-D-GalNAc residue in a chondroitin repeat."""
import numpy as np
from matplotlib.patches import Polygon
from studio import INK,C as TEAL,R as RED,G as GRAY
def galnac(a,x,y,scale,site):
    pts=np.array([[1,0],[.52,-.46],[-.58,-.46],[-1.03,.03],[-.54,.59],[.49,.59]])*scale+[x,y]
    closed=np.vstack([pts,pts[0]]);a.plot(closed[:,0],closed[:,1],c=INK,lw=1.1);a.plot(pts[1:3,0],pts[1:3,1],c=INK,lw=2)
    a.text(*pts[5],'O',ha='center',va='center',color=INK,fontsize=8,backgroundcolor='white')
    def arm(i,dx,dy,tx,col):
        base=pts[i];end=base+np.array([dx,dy])*scale;a.plot([base[0],end[0]],[base[1],end[1]],color=col,lw=1)
        a.text(end[0],end[1]+(.11 if dy>=0 else -.15)*scale,tx,ha='center',va='bottom' if dy>=0 else 'top',color=col,fontsize=7.5,weight='bold' if 'SO' in tx else 'normal')
    arm(0,.45,.18,'O–R',GRAY);arm(1,.18,-.34,'NHAc',INK);arm(2,.30,.46,'O–R′',GRAY)
    arm(3,-.24,.50,r'$\mathrm{O–SO_3^-}$' if site==4 else 'OH',RED if site==4 else GRAY)
    arm(4,.03,.52,r'$\mathrm{CH_2–O–SO_3^-}$' if site==6 else r'$\mathrm{CH_2OH}$',TEAL if site==6 else GRAY)
def chemical_panel(a):
    a.set(xlim=(0,16),ylim=(-.35,4.55));a.axis('off');a.set_aspect('equal',adjustable='box')
    a.text(.05,3.78,'Aggrecan core',weight='bold',color=INK)
    a.plot([.10,1.25],[2.65,2.65],c=GRAY,lw=5,solid_capstyle='round')
    a.text(1.05,2.11,'Ser–O',ha='center',fontsize=7)
    for j,(mk,col,name) in enumerate([('*','#BCA18A','Xyl'),('o','#BEAE76','Gal'),('o','#BEAE76','Gal'),('D','#729D9D','GlcA')]):
        xx=2+j*.75;a.plot([xx-.67,xx],[2.65,2.65],c=GRAY,lw=.85);a.scatter(xx,2.65,marker=mk,c=col,s=43,lw=.45,ec=INK,zorder=2);a.text(xx,2.10,name,ha='center',fontsize=6.7)
    a.text(.1,.76,'CS repeat',weight='bold');a.text(.1,.10,'[GlcA β1→3 GalNAc β1→4]n',fontsize=8)
    for x,site,col in [(8.3,6,TEAL),(13.4,4,RED)]:
        from matplotlib.patches import Ellipse
        a.add_patch(Ellipse((x-.57 if site==6 else x-1.29,3.55 if site==6 else 2.96),1.9,1.12,fc='#C9EAF5' if site==6 else '#FBD9D1',ec='none',zorder=-1));galnac(a,x,2.05,1.13,site);a.text(x,-.12,'CHST3 · C6' if site==6 else 'CHST11 · C4',ha='center',weight='bold',color=col,fontsize=8.6)

