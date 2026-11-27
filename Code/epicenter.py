"""Two epidemiology plates with a geographic and a directional focus respectively."""
from studio import *
from details import fresh,value
from population import D,age,country,select
from matplotlib.colors import ListedColormap, BoundaryNorm,Normalize
from matplotlib.collections import PatchCollection
from matplotlib.patches import Wedge, PathPatch
from matplotlib.path import Path as Curve
import population_atlas
from functools import lru_cache

@lru_cache(None)
def boundaries():
    geo=json.loads((SRC/'NaturalEarth10m_v5.1.2.geojson').read_text('utf8'))['features']
    bind=pd.read_csv(SRC/'ALL204_MAP_NAME_AND_BOUNDARY_BINDING.tsv',sep='\t').set_index('location')
    assert len(bind)==204 and bind.natural_earth_feature_index.notna().sum()==203
    return geo,bind

def palette(n):
    if n==1:
        edges=[4500,6000,7000,8000,9000,10500,12500,15000]
        colors=['#EAF4DF','#BADCBE','#80C6BA','#46A8AE','#327B9A','#48588C','#47295D']
    else:
        edges=[-30,-12,-6,-3,0,3,8,30]
        colors=['#183D7B','#326E9D','#4499AC','#9ECFC8','#F3D2A4','#DD9164','#AD3E57']
    cmap=ListedColormap(colors)
    return cmap,BoundaryNorm(edges,cmap.N,clip=True),edges

def equal_earth(lon,lat):
    """Spherical Equal Earth forward equations, for geographic display only."""
    lam,phi=np.radians(lon),np.radians(lat);m=np.sqrt(3)/2
    beta=np.arcsin(m*np.sin(phi));b2=beta**2;b6=b2**3
    a1,a2,a3,a4=1.340264,-.081106,.000893,.003796
    return (lam*np.cos(beta)/(m*(a1+3*a2*b2+b6*(7*a3+9*a4*b2))),
            beta*(a1+a2*b2+b6*(a3+a4*b2)))

def world(ax,shapes,fills):
    lat=np.linspace(-90,90,181)
    left=np.column_stack(equal_earth(np.full_like(lat,-180),lat))
    right=np.column_stack(equal_earth(np.full_like(lat,180),lat))
    frame=np.vstack((left,right[::-1],left[:1]))
    ax.fill(frame[:,0],frame[:,1],fc='#EDF4F4',ec='#C5D7D6',lw=.4,zorder=-4)
    for meridian in [-120,-60,0,60,120]:
        xx,yy=equal_earth(np.full_like(lat,meridian),lat);ax.plot(xx,yy,c='#D1DFDE',lw=.33,zorder=-3)
    for parallel in [-60,-30,0,30,60]:
        lon=np.linspace(-180,180,181);xx,yy=equal_earth(lon,np.full_like(lon,parallel));ax.plot(xx,yy,c='#D1DFDE',lw=.33,zorder=-3)
    pp=[];fc=[]
    for feature,patch in shapes:
        path=patch.get_path();v=path.vertices
        projected=Curve(np.column_stack(equal_earth(v[:,0],v[:,1])),path.codes)
        pp.append(PathPatch(projected));fc.append(fills.get(feature,'#D3D9DB'))
    ax.add_collection(PatchCollection(pp,facecolors=fc,edgecolors='white',linewidths=.14))
    ax.set(xlim=(frame[:,0].min()-.01,frame[:,0].max()+.01),ylim=(frame[:,1].min()-.01,frame[:,1].max()+.01),aspect='equal')
    ax.axis('off')

def geographic(p):
    f=fresh(p,'a',True);n=p.n;d=country();geo,bind=boundaries();cm,norm,edges=palette(n)
    key='r2023'if n==1 else 'r_relative_change_pct';link=bind.join(d[[key]])
    fills={int(r.natural_earth_feature_index):cm(norm(r[key])) for _,r in link.dropna(subset=['natural_earth_feature_index']).iterrows()}
    shapes=population_atlas.polygons()
    def draw(ax,lim,outline=False):
        x0,x1,y0,y1=lim;artists=[];col=[]
        for i,patch in shapes:
            points=patch.get_path().vertices
            if points[:,0].min()>x1 or points[:,0].max()<x0 or points[:,1].min()>y1 or points[:,1].max()<y0:continue
            artists.append(patch);col.append(fills.get(i,'#CDD3D8'))
        ax.add_collection(PatchCollection(artists,facecolors=col,edgecolors='white',linewidths=.19 if outline else .14))
        ax.set(xlim=(x0,x1),ylim=(y0,y1),aspect='equal',xticks=[],yticks=[]);ax.set_facecolor('#F0F5F5')
        for sp in ax.spines.values():sp.set_visible(outline);sp.set_linewidth(.38);sp.set_color('#A7B7BD')
    main=f.add_axes([.012,.325,.973,.658] if n==1 else [.015,.33,.965,.64]);world(main,shapes,fills)
    if n==1:
        top=d.nlargest(10,'n2023')
        for nm,r in top.iterrows():
            ix=int(bind.at[nm,'natural_earth_feature_index']);pr=geo[ix]['properties'];xy=equal_earth(float(pr['LABEL_X']),float(pr['LABEL_Y']))
            ar=r.count_millions_2023*1.65
            main.scatter(*xy,s=ar,fc='none',ec='white',lw=1.8,zorder=4);main.scatter(*xy,s=ar,fc='none',ec='#882344',lw=.95,zorder=5)
        for name,offset in [('China',(4,9)),('India',(-4,-10)),('United States of America',(-3,-10))]:
            if name not in top.index:continue
            pr=geo[int(bind.at[name,'natural_earth_feature_index'])]['properties']
            main.annotate({'United States of America':'USA'}.get(name,name),equal_earth(pr['LABEL_X'],pr['LABEL_Y']),xytext=offset,textcoords='offset points',ha='right'if offset[0]<0 else 'left',va='center',fontsize=5.9,color=INK,bbox={'fc':'white','ec':'none','alpha':.79,'pad':.3})
        xpos=.037
        # Symbol area follows national case counts in millions. Only the ten largest are encoded.
        for j,v in enumerate([10,50,100]):
            main.scatter(xpos+j*.090,.12,s=v*1.65,fc='none',ec=INK,lw=.65,transform=main.transAxes,zorder=6)
            main.text(xpos+j*.090,.010,str(v),transform=main.transAxes,ha='center',fontsize=5.6,color=INK)
        main.text(.008,.23,'Ten largest · cases (M)',transform=main.transAxes,fontsize=5.8,color=INK,weight='bold')
    inset_boxes=[(-90,-59,9,27),(7,29,43,56),(45,59,21,32)]
    for j,(limits,tag) in enumerate(zip(inset_boxes,['Caribbean','Central Europe','Persian Gulf'])):
        xx=.018+j*.327;yy=.128 if n==1 else .124
        ins=f.add_axes([xx,yy,.309,.18 if n==1 else .165]);draw(ins,limits,True)
        ins.text(.03,.95,tag,transform=ins.transAxes,va='top',ha='left',fontsize=5.55,color=INK,bbox=dict(fc='white',ec='none',pad=.55,alpha=.9))
    ticks=[4500,7000,9000,12500,15000] if n==1 else [-30,-12,-6,0,8,30]
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=cm),cax=f.add_axes([.19,.078,.62,.027]),orientation='horizontal',ticks=ticks,spacing='uniform');cb.ax.tick_params(labelsize=5.55,pad=.45,length=1)
    f.text(.5,.005,'Age-standardized prevalence per 100,000' if n==1 else 'Change in standardized prevalence (%)',ha='center',va='bottom',fontsize=6.25)

def tiles(values,x=0.,y=0.,w=1.,h=1.):
    if len(values)==1:return [(values.index[0],x,y,w,h)]
    total=values.sum();sums=values.cumsum().iloc[:-1]
    split=int(np.argmin(np.abs(sums-total/2)))+1
    left=values.iloc[:split];right=values.iloc[split:];q=left.sum()/total
    if w>=h:return tiles(left,x,y,w*q,h)+tiles(right,x+w*q,y,w*(1-q),h)
    return tiles(left,x,y,w,h*q)+tiles(right,x,y+h*q,w,h*(1-q))
def regional_mosaic(p):
    d=select('region','Prevalence','Both').query("geography_level=='GBD_region'").set_index('location')
    v=d['count_millions_2023'].sort_values(ascending=False);assert len(v)==21 and (v>0).all()
    f=fresh(p,'d',True);a=f.add_axes([.08,.105,.88,.83]);a.set(xlim=(0,.72),ylim=(1,0));a.axis('off');cm,norm,_=palette(1)
    names={'South Asia':'South Asia','East Asia':'East Asia','Western Europe':'W Europe','North Africa and Middle East':'N Africa / ME','High-income North America':'HI N America','Southeast Asia':'SE Asia','Eastern Europe':'E Europe','Western Sub-Saharan Africa':'W SSA'}
    rects=tiles(v,w=.72)
    for nm,x,y,w,h in rects:
        rank=v.index.get_loc(nm)+1;tone=cm(norm(d.at[nm,'r2023']));a.add_patch(Rectangle((x,y),w,h,fc=tone,ec='white',lw=.62))
        lab=names.get(nm,str(rank));color='white'if np.mean(tone[:3])<.61 else INK
        # Use identifiers in small rectangles and place the full 21-name key in source data.
        if rank<=6:
            if w<.18:lab=str(rank)
            elif lab=='HI N America':lab='HI N Am.'
            elif lab=='N Africa / ME':lab='NA / ME'
            a.text(x+w/2,y+h/2,lab+'\n'+f'{v[nm]:.0f} M',ha='center',va='center',fontsize=5.9,color=color,weight='bold',linespacing=1.05)
        elif w*h>.009:a.text(x+w/2,y+h/2,str(rank),va='center',ha='center',fontsize=5.65,color=color)
    f.text(.075,.012,'Area: cases · colour: standardized rate',fontsize=5.6)
def concentration(p):
    d=country().sort_values('n2023',ascending=False);v=d.n2023/d.n2023.sum()*100
    f=fresh(p,'i',True);a=f.add_axes([.04,.11,.92,.82]);a.set(xlim=(-1.16,1.16),ylim=(-1.12,1.12),aspect='equal');a.axis('off')
    theta=90;sel=v.iloc[:10];tones=mpl.colormaps['YlOrRd'](np.linspace(.82,.38,10))
    for val,col in zip(list(sel)+[100-sel.sum()],list(tones)+['#DCE6E8']):
        end=theta-val*3.6;a.add_patch(Wedge((0,0),1,end,theta,width=.25,fc=col,ec='white',lw=.7));theta=end
    a.text(0,.07,f'{sel.sum():.1f}%',ha='center',va='center',fontsize=16.4,weight='bold',color='#823B61')
    a.text(0,-.22,'10 of 204',ha='center',va='center',fontsize=7.3,color=INK)
    f.text(.5,.029,'Share of summed national cases',ha='center',fontsize=6.1)
def regional_change(p):
    d=select('region','Prevalence','Both').query("geography_level=='GBD_region'").set_index('location')
    old=d.n1990.rank(ascending=False);new=d.n2023.rank(ascending=False);delta=(d.n2023-d.n1990)/1000.
    pmap=plt.get_cmap('YlOrRd');f=fresh(p,'d',True);a=f.add_axes([.12,.15,.79,.78]);a.set(xlim=(-.05,1.63),ylim=(22,0),xticks=[0,1],xticklabels=['1990','2023'],yticks=[1,5,10,15,21]);a.tick_params(labelsize=5.6,length=0);a.set_ylabel('Regional case rank',fontsize=6.1);a.spines[:].set_visible(False)
    for k in delta.sort_values().index:
        mag=delta[k];col=pmap(.27+.63*mag/delta.max());a.plot([0,1],[old[k],new[k]],color=col,lw=.55+2.1*mag/delta.max(),solid_capstyle='round');a.scatter([0,1],[old[k],new[k]],s=5+mag*.13,c=[col],lw=0)
    for k,txt in [('South Asia','S Asia'),('East Asia','E Asia'),('North Africa and Middle East','NA/ME')]:
        if k not in delta:continue
        pos={'South Asia':1.0,'East Asia':4.15,'North Africa and Middle East':7.15}[k]
        a.annotate(f'{txt}\n+{delta[k]:.1f}',(1,new[k]),xytext=(1.08,pos),textcoords='data',va='center',fontsize=5.6,color=INK,linespacing=.93)
    f.text(.12,.006,'Line width = added cases (M)',fontsize=5.7)
def change_focus(p):
    official=fresh(p,'b');z=value(2,'b');yy=np.arange(len(z))
    official.errorbar(z.change,yy,xerr=[z.change-z.lo,z.hi-z.change],fmt='o',ms=3.4,c=R,lw=.8,capsize=2)
    for i,v in enumerate(z.change):official.annotate(f'{v:+.1f}%',(v,i),xytext=(5,0),textcoords='offset points',va='center',color=R,fontsize=6.1,weight='bold')
    official.axvline(0,color=G,lw=.5,ls=':');official.set(xlim=(-10,30),ylim=(1.5,-.55),yticks=yy,yticklabels=['YLD count','Std. rate'],xlabel='2010–2023 change (%)')
    f=fresh(p,'c',True);d=value(2,'c');x=d.n_relative_change_pct.to_numpy();y=d.r_relative_change_pct.to_numpy();sign_x=np.sign(x).astype(int);sign_y=np.sign(y).astype(int)
    assert 0 not in sign_x and 0 not in sign_y
    counts={(l,r):int(np.sum((sign_x==l)&(sign_y==r)))for l in (1,-1)for r in (-1,1)}
    assert sum(counts.values())==204 and counts[1,-1]==165
    col={(1,-1):C,(1,1):R,(-1,-1):B,(-1,1):Y}
    flow=f.add_axes([.03,.54,.94,.421]);flow.set(xlim=(-.19,1.19),ylim=(-.095,1.105));flow.axis('off')
    scale=.87/len(x);gap=.075
    def boundaries(order,is_left):
        cursor=1;res={}
        for val in order:
            m=sum(q for (l,r),q in counts.items()if (l if is_left else r)==val);res[val]=[cursor-m*scale,cursor];cursor-=m*scale+gap
        return res
    left=boundaries([1,-1],True);right=boundaries([-1,1],False)
    starts={k:v[1] for k,v in left.items()};ends={k:v[1] for k,v in right.items()}
    for (l,r),mass in counts.items():
        if not mass:continue
        t0,t1=starts[l],ends[r];b0,b1=t0-mass*scale,t1-mass*scale
        path=Curve([(0,b0),(.43,b0),(.57,b1),(1,b1),(1,t1),(.57,t1),(.43,t0),(0,t0),(0,b0)],[1,4,4,4,2,4,4,4,79])
        flow.add_patch(PathPatch(path,fc=col[l,r],ec='white',lw=.45,alpha=.18))
        ids=np.flatnonzero((sign_x==l)&(sign_y==r))
        # Each country occupies one lane. Within each sign class, preserve the two actual endpoint-change ranks.
        order_left=np.argsort(x[ids],kind='stable');order_right=np.argsort(y[ids],kind='stable')
        ranks_l=np.empty(mass,int);ranks_r=np.empty(mass,int)
        ranks_l[order_left]=np.arange(mass);ranks_r[order_right]=np.arange(mass)
        for pl,pr in zip(ranks_l,ranks_r):
            yl=b0+(pl+.5)*scale;yr=b1+(pr+.5)*scale
            line=Curve([(0,yl),(.43,yl),(.57,yr),(1,yr)],[1,4,4,4])
            flow.add_patch(PathPatch(line,fc='none',ec=col[l,r],lw=.44,alpha=.35 if mass>40 else .70))
        starts[l]=b0;ends[r]=b1
    for side,bounds,word in [(0,left,'Cases'),(1,right,'Rate')]:
        for k,(lo,hi) in bounds.items():
            flow.plot([side,side],[lo,hi],c=INK,lw=2.2,solid_capstyle='butt')
            loc=side-.027 if side==0 else side+.027
            flow.text(loc,(lo+hi)/2,word+' '+('↑' if k==1 else '↓')+'\n'+str(round((hi-lo)/scale)),va='center',ha='right'if side==0 else 'left',fontsize=6.6,color=INK,linespacing=1.06)
    from matplotlib import patheffects
    halo=[patheffects.withStroke(linewidth=2.2,foreground='white')]
    for mid,txt,size,tone in [(.68,'165 / 204',16,'#064D56'),(.46,'more cases · lower standardized rate',6.5,INK)]:
        flow.text(.52,mid,txt,ha='center',va='center',fontsize=size,weight='bold',color='white',path_effects=halo)
        flow.text(.52,mid,txt,ha='center',va='center',fontsize=size,weight='bold',color=tone)
    a=f.add_axes([.135,.104,.74,.34]);a.set_xscale('symlog',linthresh=25)
    xx=(min(-55,x.min()*1.1),x.max()*1.25);yy=(min(-30,y.min()-2),max(30,y.max()+2));a.set_xlim(xx);a.set_ylim(yy)
    for (l,r),n in counts.items():
        q=(sign_x==l)&(sign_y==r);co=col[l,r]
        if n:
            a.scatter(x[q],y[q],s=10,fc=co,ec='white',lw=.25,alpha=.88)
            a.text(.98 if l>0 else .015,.945 if r>0 else .035,str(n),transform=a.transAxes,ha='right'if l>0 else'left',va='top'if r>0 else'bottom',color=co,fontsize=6.4,weight='bold')
    a.axhline(0,c=G,lw=.55);a.axvline(0,c=G,lw=.55);a.set(xlabel='Change in prevalent cases (%)',ylabel='Standardized rate\nchange (%)')
    tr=a.xaxis.get_transform();top=f.add_axes([.135,.459,.74,.064],sharex=a);bins=tr.inverted().transform(np.linspace(*tr.transform(np.asarray(xx)),25));top.hist(x,bins=bins,color='#6F8B99',rwidth=.9);top.axis('off')
    right_ax=f.add_axes([.888,.104,.072,.34],sharey=a);right_ax.hist(y,bins=np.linspace(*yy,19),orientation='horizontal',rwidth=.9,color='#6F8B99');right_ax.axis('off')

