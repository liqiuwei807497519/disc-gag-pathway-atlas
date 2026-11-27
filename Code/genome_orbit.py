"""Genome coordinates share the GRCh38 length scale across chromosome sectors."""
from atlas_forms import *
from matplotlib.collections import LineCollection

def draw(p):
    bins=t('Genomewide binned display').copy();sig=t('Genomewide significant display').copy()
    lengths=[248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895]
    bounds=np.r_[0,np.cumsum(lengths)];total=bounds[-1];limit=max(sig.mlogp.max(),bins.hi.max());base=.37
    def theta(c,x):
        ch=pd.Series(c).astype(str).replace({'X':'23'}).astype(float).astype(int).to_numpy()
        return 2*np.pi*(bounds[ch-1]+np.asarray(x))/total
    bins['angle']=theta(bins.chrom,bins.pos);sig['angle']=theta(sig.chrom,sig.pos)
    leads=t('FG members').sort_values('cs_specific_prob',ascending=False).drop_duplicates('source_cs_id')
    ann=leads[['source_cs_id','chrom_num','position']].rename(columns={'chrom_num':'chrom','position':'pos'}).copy();ann['angle']=theta(ann.chrom,ann.pos)
    data=pd.concat([bins.assign(record='released bin'),sig.assign(record='unbinned'),ann.assign(record='credible-set lead')],ignore_index=True)
    f=panel(p,'a',data,'Circular FinnGen genome-wide association plot using GRCh38 chromosome lengths. Radius gives −log10(P); blue-grey ranges summarize the released background bins and dots show the unbinned records. The magenta sector highlights the CHST3 interval on chromosome 10. The dashed ring is P = 5 × 10⁻⁸. Inner ticks locate the 48 credible-set leads.')
    a=f.add_axes([.03,.13,.94,.79],projection='polar');a.set_theta_offset(np.pi/2);a.set_theta_direction(-1);a.set_axis_off();a.set_ylim(0,1.32)
    radius=lambda z:base+.63*np.asarray(z)/limit
    z=np.stack([np.c_[bins.angle,radius(bins.lo)],np.c_[bins.angle,radius(bins.hi)]],axis=1)
    a.add_collection(LineCollection(z,colors=BLUE,linewidths=.45,alpha=.75,transform=a.transData));a.scatter(bins.angle,radius(bins.lo),c='#7199B5',s=.65,lw=0,rasterized=True)
    local=sig.chrom.astype(str).eq('10')&sig.pos.between(71900000,72100000);a.scatter(sig.angle,radius(sig.mlogp),c=np.where(local,RED,BLUE),s=np.where(local,3.1,1.),lw=0,rasterized=True)
    for i,L in enumerate(lengths):
        start=bounds[i]/total*2*np.pi;span=L/total*2*np.pi;col=RED if i==9 else ('#244B70' if i%2==0 else '#A6C7CE')
        a.bar(start+span/2,.039,width=span-.007,bottom=1.02,fc=col,lw=0)
        a.text(start+span/2,1.16,'X' if i==22 else str(i+1),ha='center',va='center',fontsize=5.6,color=RED if i==9 else INKBLUE)
    for score in (10,20):
        a.plot(np.linspace(0,2*np.pi,240),np.repeat(radius(score),240),c='#BBCBD0',lw=.32,zorder=0)
        a.text(.70,radius(score),str(score),fontsize=5.6,color=INKBLUE,
               bbox={'fc':'white','ec':'none','pad':.15})
    a.plot(np.linspace(0,2*np.pi,400),np.repeat(radius(-np.log10(5e-8)),400),c=G,lw=.55,ls='--')
    a.scatter(ann.angle,np.repeat(.31,len(ann)),s=5,marker='s',c=G,linewidths=0)
    a.text(.50,.51,'Disc GWAS',transform=a.transAxes,ha='center',weight='bold',color=RED,fontsize=10)
    a.text(.50,.446,'Chr 10 · CHST3',transform=a.transAxes,ha='center',color=INK,fontsize=6.8)
    txt(f,.5,.076,'−log₁₀(P)   ·   radius increases outwards',ha='center',fontsize=6.1)
    txt(f,.5,.031,'FinnGen R13   /   GRCh38',ha='center',fontsize=5.8,color=G)

