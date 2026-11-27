from studio import *
import population_atlas as old
from population import D, age, country
from matplotlib.collections import PatchCollection
from matplotlib.colors import BoundaryNorm,ListedColormap
from matplotlib import cm
class Atlas:
    def __init__(self,num):self.p=Studio(num);self.i=0
    def ax(self,row,start,stop,title,data,legend,rows=1):
        k=chr(97+self.i);self.i+=1
        if k=='a':
            f=self.p.custom(k);a=f.add_axes([.01,.33,.98,.55]);a._key=k;a._plate=self.p.n
        else:a=self.p.axis(k)
        a.source=pd.DataFrame(data).copy()
        return a
    def finish(self):
        n=self.p.n
        axis=lambda k:self.p.tiles[k][0].axes[0]
        if n==1:
            a=axis('b')
            for i,txt in enumerate(['58.6','70.4']):a.annotate(txt,(i,[58.6,70.4][i]),xytext=(4,1),textcoords='offset points',fontsize=6.2,color=R)
            a=axis('c');v=country()
            for ix,(name,rr) in enumerate(v.nlargest(2,'n2023').iterrows()):
                a.annotate(name,(rr.count_millions_2023,rr.r2023/1000),xytext=(-5,5 if ix==0 else -5),textcoords='offset points',ha='right',fontsize=6.0,color=INK)
            a=axis('i');a.scatter([10],[55.858933],color=R,s=20,zorder=5);a.annotate('10 countries · 55.9%',(10,55.858933),xytext=(13,-14),textcoords='offset points',fontsize=6.8,weight='bold',color=R,arrowprops={'arrowstyle':'-','color':R,'lw':.6})
            a=axis('g');s=age('Both');peak=s.n2023.idxmax();v=(age('Male').n2023+age('Female').n2023)/1000
            a.annotate('50–54 y',(peak,v.loc[peak]),xytext=(-14,4),textcoords='offset points',fontsize=6.4,ha='right',color=INK)
            a=axis('f');a.text(.02,.96,'Age-specific rate',transform=a.transAxes,va='top',fontsize=6.1,color=G)
            a=axis('k');a.set_ylabel('SDI');a.set_xlabel('Age group start (years)')
        else:
            a=axis('c');a.text(.04,.04,'165 / 204',transform=a.transAxes,fontsize=8.2,weight='bold',color=C,va='bottom',bbox={'facecolor':'white','edgecolor':'none','alpha':.88,'pad':.4})
            a=axis('j');a.clear()
            d=pd.Series([207.818854,113.767633,-74.284302],index=['Growth','Ageing','Rate effect']);y0=0
            for i,(name,v) in enumerate(d.items()):
                end=y0+v;a.bar(i,abs(v),bottom=min(y0,end),color=[C,B,R][i],width=.67)
                if i<2:a.plot([i+.34,i+.66],[end,end],color=G,lw=.6,ls=':')
                a.text(i,(end+y0)/2,f'{v:+.1f}',color='white',ha='center',va='center',weight='bold',fontsize=6.6);y0=end
            a.bar(3,y0,color=INK,width=.67);a.text(3,y0+3,f'{y0:.1f}',ha='center',va='bottom',fontsize=7,weight='bold');a.set(xticks=range(4),xticklabels=['Growth','Ageing','Rates','Net'],ylabel='Cases (millions)',ylim=(0,355))
            a=axis('g');a.legend(loc='lower left',fontsize=5.9,handlelength=1,borderpad=0)
        from details import population
        from labels import apply
        population(self.p);apply(self.p)
        from epicenter import geographic,regional_mosaic,concentration,regional_change,change_focus
        from age_register import tracks
        geographic(self.p)
        if n==1:regional_mosaic(self.p);concentration(self.p)
        else:regional_change(self.p);change_focus(self.p)
        tracks(self.p);self.p.export()
def map_panel(a,d,key,cmap,norm,label):
    n=a._plate
    bind=pd.read_csv(SRC/'ALL204_MAP_NAME_AND_BOUNDARY_BINDING.tsv',sep='\t').set_index('location')
    joined=bind.join(d[[key]]);assert len(joined)==204
    if n==1:
        edges=[4500,6000,7000,8000,9000,10500,12500,15000];colors=['#F6E8B7','#ECD38A','#ECA65F','#DE7357','#BA4E67','#853F72','#473969'];ticks=[4500,7000,9000,12500,15000];lab='Standardized prevalence per 100,000'
    else:
        edges=[-30,-12,-6,-3,0,3,8,30];colors=['#163C72','#286998','#458EAB','#A6D4CF','#F3D7AF','#DF9468','#AE4057'];ticks=[-30,-12,-6,0,8,30];lab='Change in standardized prevalence (%)'
    pal=ListedColormap(colors);norm=BoundaryNorm(edges,pal.N,clip=True)
    fill={int(v.natural_earth_feature_index):pal(norm(v[key])) for _,v in joined.dropna(subset=['natural_earth_feature_index']).iterrows()}
    shapes=old.polygons()
    def draw(ax,x0,x1,y0,y1,lw):
        parts=[];fc=[]
        for i,patch in shapes:
            vs=patch.get_path().vertices
            if vs[:,0].min()>x1 or vs[:,0].max()<x0 or vs[:,1].min()>y1 or vs[:,1].max()<y0:continue
            parts.append(patch);fc.append(fill.get(i,'#CDD1D4'))
        ax.add_collection(PatchCollection(parts,facecolors=fc,edgecolors='white',linewidths=lw));ax.set(xlim=(x0,x1),ylim=(y0,y1),xticks=[],yticks=[]);ax.set_aspect('equal');ax.set_facecolor('#F4F7F7')
        for sp in ax.spines.values():sp.set_visible(True);sp.set_linewidth(.32);sp.set_color('#CBD4D7')
    draw(a,-178,180,-58,85,.15)
    regions=[('Caribbean',-90,-59,9,27),('Central Europe',7,29,43,56),('Persian Gulf',45,59,21,32)]
    f=a.figure
    for j,(name,x0,x1,y0,y1) in enumerate(regions):
        xx=.038+j*.322;ax=f.add_axes([xx,.115,.287,.175]);draw(ax,x0,x1,y0,y1,.26)
        f.text(xx,.295,name,fontsize=6.0,va='bottom',color=INK)
    bar=f.colorbar(cm.ScalarMappable(norm=norm,cmap=pal),cax=f.add_axes([.17,.079,.62,.016]),orientation='horizontal',ticks=ticks,spacing='uniform');bar.ax.tick_params(length=1,labelsize=5.6,pad=.4);bar.outline.set_visible(False);f.text(.48,.003,lab,ha='center',va='bottom',fontsize=5.8)
def ranks(a,s,lab):
    s=a.source.iloc[:,0].sort_values()
    def abbr(n):return n.replace('High-income ','HI ').replace('North Africa and Middle East','N Africa / Middle East').replace('Sub-Saharan Africa','SSA').replace('Southeast Asia','SE Asia').replace('Latin America','Latin Am.').replace('North America','N America')
    # All 21 regional values occupy distinct rows at final scale.
    c=[C]*len(s);c[-1]=R
    a.barh(range(len(s)),s,color=c,height=.64,alpha=.95)
    a.set_yticks(range(len(s)),[abbr(str(k))for k in s.index],fontsize=5.9);a.set_xlabel(lab);a.tick_params(axis='y',length=0);a.spines['left'].set_visible(False)
def run(n):
    old.Atlas=Atlas;old.mapdata=map_panel;old.rankline=ranks;old.C=C;old.R=R;old.B=B;old.P=P;old.Y=Y;old.G=G;old.INK=INK
    [old.atlas1,old.atlas2][n-1]()

