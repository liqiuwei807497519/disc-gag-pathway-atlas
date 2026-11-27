"""Production adaptation of the author-supplied replot_fig1_genetics.py. Uses archived measurements."""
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
LD_COLORS=[(.8,1.01,'#D7191C','0.8–1'),(.6,.8,'#FDAE61','.6–.8'),(.4,.6,'#66BD63','.4–.6'),(.2,.4,'#4575B4','.2–.4'),(0,.2,'#1B3B6F','0–.2')]
def ld_to_color(r2):
    if pd.isna(r2):
        return "#D0D5DD"
    for lo, hi, col, _ in LD_COLORS:
        if lo <= r2 < hi:
            return col
    return "#1B3B6F"

import json
def draw(page):
    a=page.axis('a')
    bins=t('Genomewide binned display');sig=t('Genomewide significant display')
    lengths=[248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895];offset=np.r_[0,np.cumsum(lengths)]
    def loc(d):
        ch=d.chrom.astype(str).replace({'X':'23'}).astype(int).to_numpy()
        return (offset[ch-1]+d.pos.to_numpy())/1e8,ch
    x,ch=loc(bins);color=np.where(ch%2,'#2B5C8F','#A2AEB8')
    a.vlines(x,bins.lo,bins.hi,colors=color,lw=.36);a.scatter(x,bins.lo,c=color,s=1,lw=0,rasterized=True)
    x,ch=loc(sig);a.scatter(x,sig.mlogp,c=np.where(ch%2,BLUE,'#91A3B2'),s=2,lw=0,rasterized=True)
    local=(ch==10)&sig.pos.between(71900000,72100000).to_numpy()
    a.scatter(x[local],sig.mlogp[local],c=RED,s=5.6,lw=0)
    a.axhline(-np.log10(5e-8),c='#A26362',ls=(0,(4,3)),lw=.75)
    labels=t('Six regional peak labels')
    offsets={'CHST3':(-5,5),'AC103718.1':(-8,3),'SOX5':(6,5),'AAK1':(-5,4),'DCC':(5,4),'TACC3':(5,4)}
    for row in labels.itertuples():
        p=(offset[int(row.chrom_num)-1]+row.position)/1e8;col=RED if row.gene_most_severe=='CHST3' else INK
        a.scatter(p,-np.log10(row.p),marker='D' if col==RED else 'o',s=27 if col==RED else 10,c=col,edgecolor='white',linewidth=.35,zorder=5)
        ox,oy=offsets[row.gene_most_severe]
        a.annotate(row.gene_most_severe,(p,-np.log10(row.p)),xytext=(ox,oy),textcoords='offset points',ha='right' if ox<0 else 'left',weight='bold' if col==RED else 'normal',color=col,fontsize=8.2 if col==RED else 6.2)
    a.set_ylim(0,27.8)
    ticks=np.arange(0,23,2);a.set(xticks=(offset[ticks]+np.array(lengths)[ticks]/2)/1e8,xticklabels=[str(k+1) if k!=22 else 'X' for k in ticks],xlabel='Chromosome · GRCh38',ylabel='−log10(P)');a.margins(x=.01)
    b=page.axis('b');v=t('MVP aligned loci').query("QC_status=='PASS'");x=v.FinnGen_beta_ALT.to_numpy();y=np.log(v.MVP_OR_FinnGen_ALT.to_numpy())
    b.scatter(x,y,s=15,c='#7197AF',lw=0);c=np.polyfit(x,y,1);l=np.linspace(x.min(),x.max());b.plot(l,np.polyval(c,l),c=BLUE,lw=1.05)
    from scipy.stats import t as student
    mu=np.polyval(c,l);res=y-np.polyval(c,x);q=student.ppf(.975,len(x)-2)*np.sqrt(np.dot(res,res)/(len(x)-2))*np.sqrt(1/len(x)+(l-x.mean())**2/np.sum((x-x.mean())**2))
    b.fill_between(l,mu-q,mu+q,color=BLUE,alpha=.14,lw=0,zorder=0)
    b.text(.02,.96,'31 / 33 concordant',transform=b.transAxes,va='top',color=BLUE,fontsize=6.7,weight='bold')
    k=v.FinnGen_representative.eq('10:72000036:T:C').to_numpy();assert k.sum()==1
    b.scatter(x[k],y[k],s=48,marker='o',c=RED,edgecolor='white',lw=1.1);b.annotate('CHST3 locus\nrs4148932',xy=(x[k][0],y[k][0]),xytext=(-18,-16),textcoords='offset points',ha='right',fontsize=7,color=RED,arrowprops={'arrowstyle':'-','color':RED,'lw':.5})
    b.set(xlabel='FinnGen log OR, ALT allele',ylabel='MVP EUR log OR')
    fig,_=page.tile('c');L=fig.add_gridspec(3,1,height_ratios=[1,1,.33],hspace=.07);tracks=[]
    D=t('Disease locus');Q=t('Synovium locus');Q['v']=Q.variant_id.str.replace(r'^chr','',regex=True).str.split('_').str[:4].str.join(':')
    ld=t('FIN locus LD')[['v','dosage_r2']];palette=[z[2] for z in reversed(LD_COLORS)];edges=[0,.2,.4,.6,.8,1.01]
    for i,(z,xcol,pcol,label) in enumerate([(D,'position','p','FinnGen'),(Q,'pos','pval_nominal','Synovium')]):
        v=z.merge(ld,how='left',on='v',validate='many_to_one');a=fig.add_subplot(L[i]);tracks.append(a)
        na=v.dosage_r2.isna();a.scatter(v.loc[na,xcol]/1e6,-np.log10(v.loc[na,pcol]),marker='.',color='#CFD4D3',s=7,lw=0)
        for low,hi,col in zip(edges,edges[1:],palette):
            s=v[v.dosage_r2.ge(low)&v.dosage_r2.lt(hi)];a.scatter(s[xcol]/1e6,-np.log10(s[pcol]),s=9,c=col,lw=0)
        for pos,mk,col in [(72009234,'D','#6A3D9A'),(71991935,'^',GOLD)]:
            s=v[v.v==('10:72009234:C:A' if pos==72009234 else '10:71991935:G:GA')];a.axvline(pos/1e6,ls=':',lw=.6,c=col);a.scatter(s[xcol]/1e6,-np.log10(s[pcol]),s=49,marker=mk,c=col,ec='white',lw=.3)
        if i==0:
            for base,tag,offset,color in [(71991935,'G>GA insertion',(-19,-13),GOLD),(72009234,'rs4148941',(13,-14),'#6A3D9A')]:
                vv=v[v.v==('10:72009234:C:A' if base==72009234 else '10:71991935:G:GA')];assert len(vv)==1
                a.annotate(tag,(base/1e6,-np.log10(vv[pcol].iloc[0])),xytext=offset,textcoords='offset points',fontsize=6.6,ha='right' if offset[0]<0 else 'left',color=color,weight='bold',bbox=dict(facecolor='white',edgecolor='none',pad=.1,alpha=.9),arrowprops={'arrowstyle':'-','color':color,'lw':.55})
        a.set(xlim=(71.935,72.055),ylabel=label+'\n−log10(P)');a.tick_params(labelbottom=False)
    a=fig.add_subplot(L[2]);j=json.loads((SRC/'CHST3 annotation.json').read_text('utf8'))['transcript']
    a.hlines(.48,j['start']/1e6,j['end']/1e6,color=INK,lw=.8)
    for e in j['Exon']:a.add_patch(Rectangle((e['start']/1e6,.31),max(e['end']-e['start'],1)/1e6,.35,color=TEAL))
    for e in j['UTR']:
        if e['type']=='three_prime_utr':a.add_patch(Rectangle((e['start']/1e6,.34),(e['end']-e['start'])/1e6,.28,color=RED))
    for x,col in [(72.009234,'#6A3D9A'),(71.991935,GOLD)]:a.axvline(x,ls=':',c=col,lw=.6)
    a.set(ylim=(0,1),yticks=[],xlim=(71.935,72.055),xlabel='Chr10 (Mb)   ·   CHST3 →   ·   3′ UTR in coral');a.spines['left'].set_visible(False)
    axis=tracks[0]
    handles=[mpl.patches.Patch(fc=col,label=lab) for col,lab in zip(palette,['0–.2','.2–.4','.4–.6','.6–.8','.8–1'])]
    axis.legend(handles=handles,loc='lower left',bbox_to_anchor=(0,1.01),fontsize=5.7,ncol=5,title=None,title_fontsize=6,handlelength=.7,handletextpad=.22,columnspacing=.4,borderpad=0)

    a=page.axis('d')
    k=t('Joint lead eQTL').set_index('source_context');i=t('Tian CHST3').iloc[0]
    for y,(b,se,name,col) in enumerate([(k.at[key,'slope'],k.at[key,'slope_se'],key,col) for key,col in [('synovium',RED),('low_grade',GRAY),('high_grade',GRAY),('fat_pad',GRAY)]]+[(i.slope,i.slope_se,'Cartilage · GA',TEAL)]):
        a.hlines(y,b-1.96*se,b+1.96*se,color=col,lw=1.25);a.scatter(b,y,c=TEAL if b<0 else RED,s=24)
    a.axhspan(-.48,.48,color='#E4F4FB',zorder=0);a.set(yticks=range(5),yticklabels=['Synovium · A','Low cartilage · A','High cartilage · A','Fat pad · T','Cartilage · GA'],ylim=(4.6,-.6),xlabel='eQTL slope (95% interval)');a.axvline(0,ls=':',lw=.55,c=GRAY)
    a=page.axis('e');k=t('Joint QTL priors');pr=t('Primary H4').set_index('tissue')
    for y,key in enumerate(['synovium','low_grade','high_grade','fat_pad']):
        v=k[k.tissue==key].H4;a.hlines(y,v.min(),v.max(),color=GRAY,lw=1.4);a.scatter(pr.at[key,'H4'],y,s=25,marker='D',c=TEAL if y==0 else GRAY)
    a.axhspan(-.45,.45,color='#E4F4FB',zorder=0);a.text(.73,.75,'0.869',color=BLUE,fontsize=6.7,weight='bold');a.set(yticks=range(4),yticklabels=['Synovium','Low-grade cartilage','High-grade cartilage','Fat pad'],ylim=(3.6,-.6),xlim=(-.025,1),xlabel='Posterior H4')
    a=page.axis('f');a.set(xlim=(0,10),ylim=(0,3.5));a.axis('off')
    a.plot([.3,5.5],[1.85,1.85],color=BLUE,lw=1.2)
    for x,w,col in [(.6,.55,BLUE),(2.3,.65,BLUE),(3.8,.45,BLUE),(4.25,1.1,RED)]:a.add_patch(Rectangle((x,1.60),w,.5,fc=col,ec='none'))
    a.scatter(4.68,1.84,marker='D',c='#6A3D9A',edgecolor='white',lw=.7,s=39,zorder=3)
    a.text(.4,2.55,'rs4148941 in the 3′ UTR',weight='bold',fontsize=7.0)
    a.text(.45,.65,'Heterozygous human NP',fontsize=6.8,color=GRAY)
    a.text(6.1,1.8,'A < C',fontsize=11,weight='bold',color=RED);a.text(6.1,.80,'P = 0.008',fontsize=7.2,color=INK)
    a=page.axis('g');a.set(xlim=(.33,1.68),ylim=(-.48,.75),yticks=[0],yticklabels=['Activity'],xlabel='Fold relative to C')
    a.hlines(0,.73,1,color=GRAY,lw=1.4);a.scatter([.73,1],[0,0],s=36,c=[RED,TEAL],zorder=4,ec='white',lw=.5)
    a.plot([.73,.73,1,1],[.15,.28,.28,.15],color=INK,lw=.6);a.text(.865,.38,'P = 0.02',ha='center',fontsize=6.5);a.text(.66,-.32,'A · 0.73',ha='center',color=RED,weight='bold',fontsize=6.7);a.text(1.14,-.32,'C · 1.00',ha='center',color=TEAL,fontsize=6.7);a.text(1.31,.12,'−27%',ha='center',color=RED,weight='bold',fontsize=9.3)

