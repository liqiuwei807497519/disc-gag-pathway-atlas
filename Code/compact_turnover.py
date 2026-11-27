"""Regional product stocks, measured trajectories and diagrammatic biochemical interpretation."""
import numpy as np,pandas as pd
from matplotlib import colors,patheffects
from matplotlib.path import Path
from matplotlib.patches import PathPatch,Ellipse,Polygon,RegularPolygon, FancyArrowPatch
from compact_spatial import axis,words,ink,NAVY,TEAL,PINK,BLUE,AMBER,SLATE,PALE,read
def tissue_fold(f):
    z=read('Redrawn panels/Figure 6d.tsv').dropna(subset=['6S_fold','4S_fold','ratio_fold'])
    a=axis(f,[.17,.31,.70,.57]);y=np.arange(3)
    a.axhspan(-.06,.06,color='#DCE7E9')
    a.axhline(0,c=SLATE,ls=':',lw=.65)
    for _,r in z.iterrows():
        vals=np.log2(r[['6S_fold','4S_fold','ratio_fold']].to_numpy(float));focal=r.level=='L2/3';col=PINK if focal else '#839CAB'
        a.plot(y,vals,color=col,lw=2.15 if focal else .75,alpha=1 if focal else .85,zorder=4 if focal else 2)
        a.scatter(y,vals,c=[TEAL,PINK,NAVY] if focal else col,s=28 if focal else 8,ec='white',lw=.4,zorder=6 if focal else 3)
        if focal:
            for xx,yy,v,di in zip(y,vals,[r['6S_fold'],r['4S_fold'],r.ratio_fold],[(0,6),(0,6),(2,-9)]):
                a.annotate(f'{v:.2f}×',(xx,yy),xytext=di,textcoords='offset points',ha='center',color=NAVY,weight='bold',fontsize=6.7,bbox=dict(fc='white',ec='none',pad=.2,alpha=.90),zorder=9)
    a.set(xlim=(-.19,2.28),ylim=(-1.75,3.4),xticks=y,xticklabels=['Mono-6S','Mono-4S','6S:4S'],yticks=[-1,0,1,2,3],yticklabels=['½×','1×','2×','4×','8×'],ylabel='NP / AF');ink(a);a.grid(axis='y',lw=.32,c=PALE,zorder=0);a.spines['bottom'].set_visible(False)
    words(f,.16,.949,'L2/3',color=PINK,weight='bold',fontsize=8);words(f,.36,.949,'Six other levels',color=SLATE,fontsize=6)
    r=z[z.level=='L2/3'].iloc[0]
    for j,(nm,aa,bb,col)in enumerate([('6S',r.AF_6S,r.NP_6S,TEAL),('4S',r.AF_4S,r.NP_4S,PINK),('6S:4S',r.AF_6S/r.AF_4S,r.NP_6S/r.NP_4S,NAVY)]):
        x=.15+j*.287
        words(f,x,.19,nm,weight='bold',color=col);words(f,x,.125,f'{aa:.2f} → {bb:.2f}',fontsize=6.4)
    words(f,.15,.048,'Annulus → nucleus   ·   amounts in nmol/mg dry tissue',color=SLATE,fontsize=5.6)
def phase(f):
    ds=read('Age and turnover/Human turnover feasibility');z=ds[ds.level=='L2/3'].copy()
    xx=np.linspace(.22,1.22,340);yy=np.linspace(.4,6.25,340);X,Y=np.meshgrid(xx,yy);F=X*Y
    cmap=colors.LinearSegmentedColormap.from_list('relative_inventory',['#213C70','#559BB7','#C2DEE2','#F6F2E6','#F4C49D','#DC7571','#AA325D'])
    a=axis(f,[.18,.27,.78,.59]);m=a.contourf(X,Y,np.log2(F),levels=np.linspace(-2.5,2.5,29),cmap=cmap,extend='both',zorder=0)
    for value in [.5,1.,2.,4.]:
        a.plot(xx,value/xx,color='white' if value!=1 else NAVY,ls='-' if value==1 else ':',lw=1 if value==1 else .7,zorder=2)
    obs=float(z.six_fold.iloc[0]);a.plot(xx,obs/xx,color='#9B2352',lw=1.35,zorder=3);a.axvline(1,c=SLATE,ls='--',lw=.6,zorder=1)
    a.text(.33,1.0/.33+.17,'1×  boundary',fontsize=5.8,color=NAVY,rotation=-28,path_effects=[patheffects.withStroke(linewidth=1.3,foreground='white')])
    a.text(.86,obs/.86+.25,'2.88×  observed',fontsize=5.8,color='#802245',rotation=-19,path_effects=[patheffects.withStroke(linewidth=1.2,foreground='#FDF4E9')])
    markers={'Equal loss':'o','HYAL1':'D','SPAM1':'s'}
    for r in z.itertuples():
        xx0=obs/r.required_relative_input_shared_rates;yy0=r.required_relative_input_shared_rates
        a.scatter(xx0,yy0,marker=markers[r.anchor],s=33,c=TEAL if r.anchor=='Equal loss' else NAVY,ec='white',lw=.8,zorder=6)
        offsets={'Equal loss':(5,-12),'HYAL1':(10,9),'SPAM1':(-12,13)}
        ox,oy=offsets[r.anchor];a.annotate(f'{yy0:.2f}×',(xx0,yy0),xytext=(ox,oy),textcoords='offset points',ha='left' if ox>0 else 'right',fontsize=6.2,weight='bold',color=NAVY,zorder=7,arrowprops=dict(arrowstyle='-',lw=.55,color=NAVY),bbox=dict(fc='white',alpha=.9,ec='none',pad=.55))
    a.set(xlabel='Relative 6S allocation  p₁/p₀',ylabel='Chain input  J₁/J₀',xlim=(.22,1.22),ylim=(.4,6.25),xticks=[.25,.5,.75,1,1.2],yticks=[1,2,3,4,5,6]);ink(a)
    words(f,.17,.938,'L2/3',weight='bold',color=PINK,fontsize=8);words(f,.36,.938,'Shared regional loss constants',fontsize=6.0)
    bar=axis(f,[.20,.13,.28,.025]);bar.imshow([np.linspace(-2.5,2.5,200)],aspect='auto',cmap=cmap);bar.axis('off')
    words(f,.20,.084,'−2.5',fontsize=5.6);words(f,.48,.084,'+2.5',ha='right',fontsize=5.6);words(f,.54,.138,'log₂ 6S amount fold',fontsize=5.6)
    words(f,.15,.038,'● Equal loss   ◆ HYAL1   ■ SPAM1',fontsize=5.6)
    z['relative_allocation']=obs/z.required_relative_input_shared_rates
    return z,'Contours show predicted regional 6S abundance at steady state. The black unit contour is the threshold J₁/J₀ = p₀/p₁. The three L2/3 markers lie on the observed 2.88-fold contour and correspond to the three loss-selectivity assumptions. For p₁/p₀ below one, positional allocation and the 6S:4S ratio both fall under common regional loss rates.'
def mechanism(f):
    a=axis(f,[.035,.035,.94,.895],True);a.set(xlim=(0,100),ylim=(0,100))
    def txt(x,y,s,fs=6,**kw):
        args=dict(ha='left',va='center',fontsize=fs,color=NAVY);args.update(kw);return a.text(x,y,s,**args)
    def wire(points,col=SLATE,style='-',lw=.8):
        vertices=points;codes=[Path.MOVETO,Path.CURVE4,Path.CURVE4,Path.CURVE4]
        a.add_patch(PathPatch(Path(vertices,codes),fc='none',ec=col,lw=lw,ls=style))
    def glycan(x0,y0,level,label,col):
        for i in range(4):
            x=x0+i*5.3
            if i<3:a.plot([x,x+5.3],[y0,y0],c=SLATE,lw=.8)
            if i%2==0:a.add_patch(Polygon([(x,y0+1.75),(x+1.65,y0),(x,y0-1.75),(x-1.65,y0)],ec='#326B97',fc='#759DC0',lw=.6,zorder=3))
            else:
                a.add_patch(RegularPolygon((x,y0),4,radius=2.1,orientation=np.pi/4,fc='#F1C981',ec='#B5813E',lw=.55,zorder=3))
                side=2.65 if level==6 else -2.65
                a.plot([x,x+1.45],[y0+np.sign(side),y0+side],c=col,lw=.9);a.scatter(x+1.45,y0+side,s=7,c=col,zorder=4)
        txt(x0+20,y0,label,6.1,weight='bold',color=col)
    # Population age profile is a measured series and provides context for the disc-specific data.
    ages=read('Age and turnover/Verified global age components').query("sex=='Both' and age_start>=5").sort_values('age_start')
    for r in ages.itertuples():
        x=4+(r.age_start-5)*.29;h=6*r.net_change/ages.net_change.max()
        a.plot([x,x],[91,91+h],c=PINK if 50<=r.age_start<90 else '#A8B8C2',lw=1.7)
    txt(36,96,'50–89 years',7.8,weight='bold');txt(36,90.1,'67% of net global case growth',5.9)
    a.plot([3,96],[85,85],c=PALE,lw=.85)
    droplet=Path([(3.7,74),(1,76),(3.3,79),(5.6,82),(6.9,79),(9.5,76),(7.0,74),(6.3,73),(4.2,73),(3.7,74)],[Path.MOVETO]+[Path.CURVE4]*9)
    a.add_patch(PathPatch(droplet,fc='#4C72A2',ec=BLUE,lw=.5))
    for h0 in range(2):
        v=np.linspace(0,1,35);a.plot(49+2.2*np.sin(2*np.pi*v+h0*np.pi),72.5+9*v,c=TEAL if h0==0 else '#83B7BC',lw=1)
    for yy in [.15,.36,.6,.87]:
        wd=2.2*np.sin(2*np.pi*yy);a.plot([49-wd,49+wd],[72.5+9*yy]*2,color='#8BADB5',lw=.5)
    txt(11,78,'FUT8',7.3,weight='bold',color=BLUE);txt(11,72,'Blood eQTL',5.8);txt(56,78,'CHST3',7.3,weight='bold',color=TEAL);txt(56,72,'Synovial QTL · NP allelic RNA',5.6)
    from spine_art import draw_asset
    def asset(name,x,y,w,h):
        z=f.add_axes([.035+.94*x/100,.035+.895*y/100,.94*w/100,.895*h/100]);draw_asset(z,'Artwork/'+name)
    asset('vector_03_spine_segment.svg',1.5,43,16,27)
    asset('vector_04_disc_cutaway.svg',17,46,27,23)
    asset('vector_10_np_cell_with_matrix.svg',48,49,22,17)
    wire([(12,57),(15,57),(16,58),(18.5,59)],TEAL,lw=.65)
    wire([(36,57),(40,59),(44,61),(50,61)],TEAL,style='--',lw=.65)
    txt(73,61,'Cartilage-',6.3,weight='bold',color=TEAL);txt(73,55.4,'matrix NP',6.3,weight='bold',color=TEAL);txt(73,49.8,'6/6 cohorts',5.6)
    txt(4,40,'L2/3',6.8,weight='bold',color=NAVY);txt(20,40,'Measured NP / AF',5.8,color=SLATE)
    glycan(7,31,6,'6S  2.88×',TEAL);glycan(55,31,4,'4S  5.83×',PINK)
    a.plot([4,96],[23.5,23.5],c=PALE,lw=.8)
    txt(4,18,'6S:4S   0.49×',7.3,weight='bold',color=PINK)
    txt(4,7,'Steady state',5.8,color=SLATE);txt(39,13,'Shared loss → higher input',6,weight='bold');txt(39,5.7,'Fixed input → slower loss',6)
    records=pd.DataFrame([('Age context','50–89 years; 67.0% of the net increase'),('Blood QTL','FUT8'),('Joint QTL / NP allelic RNA','CHST3'),('NP cell state','Cartilage-matrix; 6/6 positive, 3/6 BH significant'),('Human L2/3','6S ×2.88; 4S ×5.83; 6S:4S ×0.49'),('Conditional turnover','Shared rates require greater input; fixed input requires slower loss')],columns=['layer','measurement_or_condition'])
    return records,'The age profile places low-back-pain caseload growth in population context. Blood FUT8 and synovial CHST3 QTL evidence come from distinct tissues. NP allelic RNA, NP cell states and regional chemistry provide separate human observations. Glycan symbols distinguish positional modifications. The two turnover predictions depend on the stated assumptions.'

