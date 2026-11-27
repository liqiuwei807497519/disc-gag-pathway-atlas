from studio import *
from supporting import make_s1,make_s2,make_s3,make_s4,make_s5,make_s6,make_s7
from details import fresh,effect_rows,ref,rug
def run(num):
    if num in (8,9):
        import support_design
        page=Studio('S'+str(num))
        for key in page.boxes:page.axis(key)
        page.export();return
    p=Studio('S'+str(num));[make_s1,make_s2,make_s3,make_s4,make_s5,make_s6,make_s7][num-1](p)
    ax=lambda k:p.tiles[k][0].axes[0]
    if num==1:
        for k in ['a','b']:
            a=ax(k)
            for i in range(1,7,2):a.axhspan(i-.45,i+.45,color='#EAF1F3',zorder=-3)
        for k in ['a','b','f']:
            a=ax(k);a.legend(loc='lower center',bbox_to_anchor=(.5,1.01),ncol=3,fontsize=5.8,borderpad=.1)
    if num==2:
        for k,co in [('a','GSE153066'),('b','GSE70362')]:
            a=ax(k);d=t('Workbook RNA donor inputs');w=d.query('source==@co').pivot(index='donor',columns='gene',values='expression').rank()
            for target,col in [('ACAN',C),('COL2A1',P)]:
                sub=w[['CHST3',target]].dropna()
                if len(sub)>=3:
                    fit=np.polyfit(sub.CHST3,sub[target],1);xx=np.linspace(sub.CHST3.min(),sub.CHST3.max());a.plot(xx,np.polyval(fit,xx),color=col,lw=.95,alpha=.75)
            rug(a,w.CHST3,color=G)
        for k,tar in [('c','ACAN'),('d','COL2A1')]:
            a=ax(k);full=t('Donor verification');v=t('Donor deletions');w=full[full.target==tar]
            for i,r in enumerate(w.itertuples()):
                d=v[(v.cohort==r.cohort)&(v.target==tar)];a.scatter(d.rho,np.full(len(d),i)+np.linspace(-.13,.13,len(d)),c=P,alpha=.48,s=6,lw=0)
    if num==3:
        for k in ['b','c']:ax(k).axvline(100,c=C,lw=.6,ls=':',zorder=-1)
        ax('c').legend(loc='lower center',bbox_to_anchor=(.5,1),ncol=2,fontsize=5.6,borderpad=.1)
    if num==4:
        a=ax('a');a.axvspan(32.5,40.5,fc='#FADD89',alpha=.07,zorder=3)
    if num==5:
        for k in ['b','d']:
            a=ax(k);a.set_xticks(np.arange(-.5,len(a.get_xticks()),1),minor=True);a.set_yticks(np.arange(-.5,len(a.get_yticks()),1),minor=True);a.grid(which='minor',c='white',lw=.45);a.tick_params(which='minor',length=0)
    if num==6:
        a=fresh(p,'c');v=t('FG tuples');c=t('contact_CS_gene_pairs');m=t('model_CS_gene_pairs')
        counts=[45,15,46];a.bar([0,1,2],counts,color=[B,C,Y],width=.66)
        for i,x in enumerate(counts):a.text(i,x+1,str(x),ha='center',weight='bold',fontsize=6.5)
        a.set(xticks=range(3),xticklabels=['Contact','Both','Model'],ylabel='CS–gene pairs',ylim=(0,54))
        a=ax('d');v=t('Reporter counts')
        for i,r in enumerate(v.itertuples()):a.text(r.measured+2,i,str(int(r.measured)),va='center',fontsize=5.6)
        a.margins(x=.12)
    if num==7:
        a=fresh(p,'b');v=t('Disc enzyme observations').query("region=='NP'");keys=list(v.gene.drop_duplicates());profiles=list(v.profile.drop_duplicates());assert len(profiles)==6
        m=v.pivot(index='gene',columns='profile',values='source_log2_LFQ').reindex(index=keys,columns=profiles)
        mm=m.copy();mm.columns=[str(i+1)for i in range(len(profiles))]
        heat(a,mm,limit=(np.floor(np.nanmin(mm)),np.ceil(np.nanmax(mm))),cmap=SEQ,label='Source log2 LFQ');a.set_xlabel('Central profile');a.tick_params(axis='x',labelrotation=0)
        a=ax('e');a.axvspan(2.50,5.50,fc='#FAEDF0',zorder=-3)
    from supplement_focus import apply
    apply(p);p.export()
if __name__=='__main__':
    import sys
    for n in (list(map(int,sys.argv[1:])) or range(1,10)):
        run(n);print('Supplementary figure',n,flush=True)

