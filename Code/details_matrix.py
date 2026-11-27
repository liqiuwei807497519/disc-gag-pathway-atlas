from details import *
from matplotlib.patches import Ellipse
from scipy.stats import rankdata
def spatial(p):
    a=axis(p,'d');a.text(.98,.035,'ρ 0.57  ·  adjusted 0.28',transform=a.transAxes,ha='right',fontsize=6.15,color=INK,weight='bold')
    a=axis(p,'f');a.text(.12,.64,'3.59×',transform=a.transAxes,ha='left',va='top',fontsize=7.0,color=R,weight='bold')
    a=fresh(p,'h');v=value(5,'h');m=v.pivot(index=['spine','level'],columns='reference',values='delta')[['Deposited','All ref.','Non-COL ref.']]
    for (dn,l),q in m.iterrows():
        col=B if dn=='young' else R;special=dn=='aged' and l=='L4/5';a.plot(range(3),q,marker='D' if dn=='aged' else 'o',ls='--' if special else '-',lw=1.8 if special else .9,c=col,alpha=1 if special else .68,ms=3.3 if special else 2.4)
        if special:a.annotate('59 y · L4/5',(2,q.iloc[-1]),xytext=(-5,4),textcoords='offset points',ha='right',fontsize=6.0,color=R,weight='bold')
    ref(a,False);a.set_xticks(range(3),['Deposited','All proteins','Exclude 4 COLs']);a.set_ylabel('NP − outer AF (log2)')
    a=axis(p,'i');q=value(5,'i');a.scatter(q.young_median,q.older_median,s=5,facecolors='none',edgecolors='#7B97A5',lw=.24,alpha=.36)
    sel=q[q.gene=='CHST3'].iloc[0];a.annotate('CHST3',(sel.young_median,sel.older_median),xytext=(2,8),textcoords='offset points',fontsize=5.9,color=R,weight='bold')
    a=fresh(p,'j');m=value(5,'j');yy=np.arange(len(m));a.hlines(yy,m.Site,m.Adjusted,color='#C0C9C9',lw=1.5);a.scatter(m.Site,yy,c=C,s=12,label='Site');a.scatter(m.Adjusted,yy,c=R,s=14,marker='D',label='Adjusted');ref(a);a.set_yticks(yy,m.index,fontsize=5.8);a.set_xlabel('Spearman ρ');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.52,1),fontsize=5.5)
    a=fresh(p,'k');d=value(5,'k');iy=np.arange(len(d))
    a.errorbar(d.difference,iy+.10,xerr=[d.difference-d.ci_lo,d.ci_hi-d.difference],fmt='o',c=B,ms=3,capsize=2,lw=.9,label='Crude, 95% CI');a.scatter(d.age_sex_adjusted_difference,iy-.12,s=17,marker='D',c=R,label='Adjusted');ref(a);a.set(yticks=iy,yticklabels=d.index,ylim=(-.55,1.55),xlabel='Severe − mild');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.51,1),fontsize=5.45)
    a=fresh(p,'l');d=t('Workbook ACAN domain coverage');m=d.pivot(index='region',columns=['donor','level'],values='coverage_fraction').reindex(['G1','IGD','G2','KS','CS1','CS2','G3']);m=m[[ (dn,lv)for dn in ['young','aged']for lv in ['L3/4','L4/5','L5/S1'] ]];m.columns=['16·3/4','16·4/5','16·5/S1','59·3/4','59·4/5','59·5/S1']
    heat(a,m,limit=(0,1),cmap=SEQ,label='Sequence coverage');a.tick_params(axis='x',labelrotation=0,labelsize=5.7);a.axvline(2.5,c='white',lw=2)
def chemistry(p):
    from chemistry_art import galnac
    f=fresh(p,'a',True)
    from spine_art import draw_asset
    draw_asset(f.add_axes([.006,.075,.165,.82]),'Aggrecan.svg')
    a=f.add_axes([.168,.025,.82,.86]);a.axis('off');a.set(xlim=(0,26),ylim=(0,4.3))
    # Three linked biochemical details use the full-width graphic.
    a.plot([.6,2.1],[2.15,2.15],c='#546F87',lw=5.5,solid_capstyle='round');a.text(.52,3.18,'Aggrecan',weight='bold',fontsize=7.1);a.text(.74,1.32,'Ser–O',fontsize=6.3)
    for j,(mk,col,label) in enumerate([('*','#E89445','Xyl'),('o','#F0C544','Gal'),('o','#F0C544','Gal'),('D','#4598C3','GlcA')]):
        x=2.8+j*1.12;a.plot([x-1,x],[2.15,2.15],c=G,lw=1);a.scatter(x,2.15,c=col,s=46,marker=mk,ec=INK,lw=.4,zorder=3);a.text(x,1.45,label,ha='center',fontsize=6.15)
    a.text(3.25,.32,'Tetrasaccharide linker',fontsize=6.3,color=G,ha='center')
    a.plot([6.15,7.30,8.55],[2.15,2.15,2.15],c=G,lw=1.0,ls=':');a.text(7.8,3.16,'Chondroitin repeat',fontsize=7,weight='bold');a.text(7.9,1.44,'[GlcA–GalNAc]ₙ',fontsize=7,color=INK)
    for x,site,c in [(15.0,6,C),(22.1,4,R)]:
        a.add_patch(Ellipse((x,2.16),5.8,3.83,facecolor='#EDF7F5'if site==6 else'#FCF0F1',edgecolor='none',zorder=-4))
        galnac(a,x,2.02,.90,site);a.text(x,.01,'CHST3  ·  C6' if site==6 else 'CHST11  ·  C4',ha='center',va='bottom',weight='bold',color=c,fontsize=7.4)
    d=t('Gurr regional amounts');lv=list(d.level.unique())
    for k,field,col in [('b','cs6_nmol_mg',C),('c','cs4_nmol_mg',R)]:
        a=fresh(p,k);m=d.pivot(index='level',columns='region',values=field).reindex(lv)
        ids=np.arange(len(m));focus=lv.index('L2/3');a.axhspan(focus-.42,focus+.42,color='#F6E1A1',alpha=.63,zorder=-2)
        for i,v in enumerate(m.itertuples()):
            if np.isfinite(v.NP) and np.isfinite(v.AF):a.hlines(i,v.AF,v.NP,color=col,lw=1.0,alpha=.58)
        a.scatter(m.AF,ids,c='white',ec=G,s=13,marker='D',lw=.65,label='AF',zorder=3);a.scatter(m.NP,ids,s=17,c=col,ec='white',lw=.35,label='NP',zorder=3)
        a.set(yticks=ids,yticklabels=lv,xlabel='nmol / mg dry tissue');a.invert_yaxis();a.tick_params(axis='y',labelsize=5.7);minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.5,1.0),fontsize=5.4)
    a=fresh(p,'e');q=t('Human disc regional ratios').query('included_in_figure==True')
    tags=['Middle','Older','Juvenile','Mature'];styles={'NP':(C,'o'),'Anterior AF':(R,'<'),'Posterior AF':(Y,'>'),'AF':(B,'D')}
    for i,st in enumerate(tags):
        z=q[q.stratum==st];a.hlines(i,z.ratio_6S_to_4S.min(),z.ratio_6S_to_4S.max(),color=G,lw=1)
        for rr in z.itertuples():
            col,mk=styles[rr.region];a.scatter(rr.ratio_6S_to_4S,i+({'Anterior AF':-.09,'Posterior AF':.09}.get(rr.region,0)),s=18,marker=mk,fc=col,ec='white',lw=.25)
    ref(a,True,1);a.set(yticks=range(4),yticklabels=tags,xlabel='Mono-6S / mono-4S');a.invert_yaxis()
    minileg(a,handles=[Line2D([],[],marker=mk,ls='',mfc=col,mec=col,ms=3,label={'Anterior AF':'Ant. AF','Posterior AF':'Post. AF'}.get(k,k))for k,(col,mk)in styles.items()],ncol=2,loc='lower center',bbox_to_anchor=(.5,1.0),fontsize=5.35)
    for k,xcol,ycol in [('g','cs6_nmol_mg_NP_over_AF','cs6_mol_pct_NP_over_AF'),('l','total_nmol_mg_dry_NP_over_AF','cs6_cs4_NP_over_AF')]:
        a=axis(p,k);m=t('Gurr matched levels').set_index('level');rr=m.loc['L2/3'];a.scatter(rr[xcol],rr[ycol],marker='D',s=26,c=Y,ec=INK,lw=.4,zorder=4);a.annotate('L2/3',(rr[xcol],rr[ycol]),xytext=(3,5),textcoords='offset points',color='#845B13',fontsize=5.8,weight='bold')
    a=fresh(p,'h');m=value(6,'h');inds=np.arange(len(m))
    for j,(age,col)in enumerate([('Middle',C),('Older',R)]):
        a.scatter(m[age],inds+(j-.5)*.22,s=20,marker='o' if j==0 else 'D',c=col,label=age)
    for i,(_,rr)in enumerate(m.iterrows()):a.plot(rr.to_numpy(),[i-.11,i+.11],c=G,lw=.65,zorder=0)
    a.set(yticks=inds,yticklabels=['Ant. AF','NP','Post. AF'],xlabel='Unsulfated (mol %)');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=5.4)
    a=fresh(p,'j');m=value(6,'j');v=m.ratio_6_to_4;a.barh(np.arange(4),v,color=[C,B,R,R],height=.51)
    for i,z in enumerate(v):a.text(z+.025,i,f'{z:.3g}',va='center',fontsize=6.0,weight='bold')
    a.set(yticks=range(4),yticklabels=['Father','Mother','Sib 1','Sib 2'],xlabel='Urinary 6S / 4S',xlim=(0,1.75));a.invert_yaxis()
    a=fresh(p,'k');m=value(6,'k').loc[['Control 1','Control 2','Case 1','Case 2']];bottom=np.zeros(4)
    for col,tone in [('mono4S',R),('mono6S',C),('0S','#B5C3C9'),('2S6S',Y),('4S6S',P)]:
        v=m[col].to_numpy();ok=np.isfinite(v);ix=np.flatnonzero(ok);a.barh(ix,v[ok],left=bottom[ok],color=tone,height=.66,label=col.replace('mono',''),lw=.2,ec='white');bottom[ok]+=v[ok]
    a.set(yticks=range(4),yticklabels=['Ctrl 1','Ctrl 2','Case 1','Case 2'],xlim=(0,100),xlabel='Reported product share (%)');a.invert_yaxis();minileg(a,ncol=3,loc='lower center',bbox_to_anchor=(.5,1),fontsize=5.3)
    a=fresh(p,'m');m=value(6,'m');m.index=m.index.str.replace('FAM20C ','');y=np.arange(len(m));a.hlines(y,m['Total CS'],m['6S:4S'],color='#A1ADAC',lw=.9);a.scatter(m['Total CS'],y,c=B,s=13,label='Total');a.scatter(m['6S:4S'],y,c=R,marker='D',s=13,label='6S:4S');ref(a);a.set(yticks=y,yticklabels=m.index,xlabel='Change from mock (%)');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.55,1),fontsize=5.5)
def function(p):
    for key in ['a','b']:
        a=axis(p,key);a.text(.74,.97,'Affected siblings',va='top',ha='center',transform=a.transAxes,color='#6A7283',fontsize=5.65)
    a=axis(p,'d');a.axvspan(-.48,.47,color='#EAF2F5',alpha=.55,zorder=-4)
    for k,name in [('e','B3GALT6'),('f','B3GAT3')]:
        a=axis(p,k);a.axvline(50,c=G,lw=.48,ls=':',alpha=.8)
    a=fresh(p,'h');m=value(7,'h');cols=['CS_DS','HS'];ix=np.arange(len(m))
    for j,(col,cc)in enumerate(zip(cols,[C,P])):
        y=m[col].to_numpy();ok=np.isfinite(y);a.bar(ix[ok]+(j-.5)*.38,np.log10(1+y[ok]),width=.36,color=cc,label='CS/DS' if j==0 else 'HS')
        a.scatter(ix[~ok]+(j-.5)*.38,np.full((~ok).sum(),.04),marker='x',s=8,c=G,lw=.6)
    a.set_xticks(ix,m.index,rotation=45,ha='right',rotation_mode='anchor');a.set_ylabel('log10(1 + pmol)');minileg(a,ncol=2,loc='upper right',fontsize=5.8)
    a=fresh(p,'j');m=value(7,'j');a.hlines(range(len(m)),m.WT_percent,m.WT_increment_percent,color=G,lw=.85);a.scatter(m.WT_percent,range(len(m)),c=C,s=11,label='WT');a.scatter(m.WT_increment_percent,range(len(m)),c=R,marker='D',s=12,label='Net WT');a.set_yticks(range(len(m)),m.index,fontsize=5.5);ref(a);a.set_xlabel('Recovery (%)');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=5.3)
    a=axis(p,'l');a.images[0].set_cmap(LinearSegmentedColormap.from_list('product',['#FAEDD2','#ECAC6B','#C25569','#633767']).with_extremes(bad='#E0E5E6'))

