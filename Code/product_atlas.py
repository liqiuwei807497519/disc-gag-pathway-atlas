from atlas_ink import *
def tissue(p):
    f=fresh(p,'d',True);d=t('Gurr regional amounts');levels=d.level.drop_duplicates().tolist()
    af=d[d.region=='AF'].set_index('level').loc[levels];np_=d[d.region=='NP'].set_index('level').loc[levels]
    absolute=pd.DataFrame({'6S AF':af.cs6_nmol_mg,'6S NP':np_.cs6_nmol_mg,'4S AF':af.cs4_nmol_mg,'4S NP':np_.cs4_nmol_mg})
    rel=np_[['cs6_nmol_mg','cs4_nmol_mg','cs6_cs4']]/af[['cs6_nmol_mg','cs4_nmol_mg','cs6_cs4']]
    rel.columns=['6S','4S','6S:4S'];ii=levels.index('L2/3')
    save('6d nine-level products',absolute.join(rel.add_prefix('NP over AF ')))
    left=f.add_axes([.155,.39,.439,.45]);right=f.add_axes([.632,.39,.323,.45])
    z=np.log10(1+absolute);im=mesh(left,z,0,3,cmap=SEA);im2=mesh(right,np.log2(rel),-3,3,cmap=BAL)
    cohort_ticks(left,levels);left.set_xticks(range(4),['AF','NP','AF','NP'],fontsize=6);right.set_xticks(range(3),list(rel),fontsize=6)
    for ax,m in [(left,absolute),(right,rel)]:
        ax.add_patch(Rectangle((-.5,ii-.5),m.shape[1],1,fc='none',ec=HOT,lw=1.5,clip_on=False,zorder=5))
        for j in range(m.shape[1]):
            for k in range(len(m)):
                vv=m.iat[k,j]
                if np.isfinite(vv):
                    norm=(np.log10(1+vv)/3)if ax==left else (np.log2(vv)+3)/6
                    dark=norm>.64 if ax==left else norm<.18 or norm>.8
                    ax.text(j,k,(f'{vv:.1f}' if ax==left else f'{vv:.2f}'),ha='center',va='center',fontsize=5.6,color='white' if dark else INK,weight='bold'if k==ii else 'normal')
    left.axvline(1.5,color='white',lw=1.5)
    f.text(.265,.86,'Mono-6S',ha='center',color=OCEAN,fontsize=6.7,weight='bold');f.text(.485,.86,'Mono-4S',ha='center',color=HOT,fontsize=6.7,weight='bold')
    f.text(.796,.86,'NP / AF',ha='center',fontsize=6.8,weight='bold',color=INKBLUE)
    f.text(.152,.93,'Human disc · nmol/mg dry tissue',fontsize=6.2,color=INKBLUE)
    scalebar(f,im,[.215,.292,.26,.015],[0,1,2,3]);scalebar(f,im2,[.674,.292,.25,.015],[-3,0,3])
    f.text(.347,.223,'log10(1 + amount)',ha='center',fontsize=5.55);f.text(.799,.223,'log2 ratio',ha='center',fontsize=5.55)
    v=rel.loc['L2/3'];f.text(.065,.103,'L2/3',weight='bold',fontsize=8.3,color=INKBLUE)
    f.text(.25,.105,f'{v["6S"]:.2f}',color=OCEAN,weight='bold',fontsize=12.8);f.text(.405,.105,'÷',color=G,fontsize=11)
    f.text(.49,.105,f'{v["4S"]:.2f}',color=HOT,weight='bold',fontsize=12.8);f.text(.646,.105,'=',color=G,fontsize=11)
    f.text(.743,.105,f'{v["6S:4S"]:.2f}×',color=INKBLUE,weight='bold',fontsize=12.8)
def engineered(p):
    f=fresh(p,'c',True);d=t('CHO full matrix');gs=list(d.genotype.drop_duplicates());keys=list(d[['gag_class','analyte']].drop_duplicates().itertuples(index=False,name=None))
    m=d.pivot(index=['gag_class','analyte'],columns='genotype',values='value').reindex(index=pd.MultiIndex.from_tuples(keys),columns=gs);assert m.shape==(17,41)
    l=.11;w=.86;aa=f.add_axes([l,.517,w,.335]);im=mesh(aa,np.log10(1+m),0,np.ceil(np.log10(1+m).max().max()),cmap=SEA)
    lab=[val if val!='Total'else ('Σ CS/DS'if cls=='CS_DS'else'Σ HS') for cls,val in keys];cohort_ticks(aa,lab)
    cs=m.loc['CS_DS'].drop(index='Total');den=m.loc[('CS_DS','Total')].where(lambda s:s>0)
    share=cs.div(den,axis=1)*100;assert np.isclose(share.at['D0a6','Chst3 KI'],100*47.1/69.7,rtol=1e-4)
    save('7c disaccharide fraction',share);bot=f.add_axes([l,.315,w,.145]);im2=mesh(bot,share,0,100,cmap=LinearSegmentedColormap.from_list('product_share',['#F1EEE1','#EAA551','#D45864','#7B245D']));cohort_ticks(bot,share.index)
    bot.set_xticks(range(41),gs,rotation=73,ha='right',rotation_mode='anchor',fontsize=5.6)
    ix=gs.index('Chst3 KI')
    for a,iy in [(aa,keys.index(('CS_DS','D0a6'))),(bot,share.index.get_loc('D0a6'))]:
        a.axvline(ix-.5,color=HOT,lw=.65);a.axvline(ix+.5,color=HOT,lw=.65);a.add_patch(Rectangle((ix-.48,iy-.48),.96,.96,fc='none',ec='#F2406A',lw=1.6))
    aa.axhline(sum(u[0]=='CS_DS'for u in keys)-.5,color='white',lw=1.15)
    ann=f.add_axes([l,.863,w,.025]);ann.set(xlim=(-.5,40.5),ylim=(0,1));ann.axis('off')
    for lo,hi,co in [(0,1,G),(1,7,AMBER),(7,12,OCEAN),(12,19,B),(19,27,P),(27,33,'#749687'),(33,41,HOT)]:ann.add_patch(Rectangle((lo-.5,0),hi-lo,1,fc=co,ec='white',lw=.45))
    f.text(l,.925,'41 genotypes',fontsize=7,weight='bold',color=INKBLUE);f.text(.49,.925,'Chst3 KI · mono-6S   47.1 pmol / 67.6%',fontsize=6.55,weight='bold',color=HOT)
    f.text(l,.475,'CS/DS · fraction of measured class total',fontsize=5.9,color=INKBLUE)
    scalebar(f,im,[.20,.091,.22,.015],[0,1,2,3]);scalebar(f,im2,[.64,.091,.22,.015],[0,50,100])
    f.text(.31,.032,'log10(1 + pmol)',ha='center',fontsize=5.7);f.text(.75,.032,'CS/DS (%)',ha='center',fontsize=5.7)

