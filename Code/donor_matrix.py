from atlas_ink import *
def draw(p):
    from details import fresh
    f=fresh(p,'d',True)
    obs=t('Disc matrix donor profiles');order=pd.read_csv(SRC/'Disc matrix donor order.tsv',sep='\t').sort_values('column')
    declared=list(order.source.drop_duplicates())
    key=obs[obs.gene=='CHST3'][['source','donor','expression','age']].copy()
    order=order.merge(key,on=['source','donor'],validate='one_to_one');order['study_code']=order.source.map({g:i for i,g in enumerate(declared)})
    order=order.sort_values(['study_code','expression','column'],kind='stable')
    assert len(order)==72 and order.age.notna().sum()==48
    save('4d within-series donor order',order.set_index(['source','donor']))
    cols=list(order[['source','donor']].itertuples(index=False,name=None))
    genes=['XYLT1','XYLT2','B4GALT7','B3GALT6','B3GAT3','CHSY1','CHSY3','CHPF','CHPF2','CHST3','SMAD3','SOX9','ACAN','COL2A1','COMP','MMP3']
    m=obs.pivot(index='gene',columns=['source','donor'],values='within_source_gene_z').reindex(index=genes,columns=pd.MultiIndex.from_tuples(cols));assert m.shape==(16,72) and m.notna().all().all()
    a=f.add_axes([.109,.378,.862,.510]);vmax=np.max(np.abs(m.to_numpy()));im=mesh(a,m,-vmax,vmax,cmap=BAL);a.set(yticks=range(len(genes)),yticklabels=genes,xticks=[]);a.tick_params(axis='y',labelsize=5.9,pad=6.3)
    for tck in a.get_yticklabels():
        if tck.get_text()in ['CHST3','ACAN','COL2A1']:tck.set_weight('bold');tck.set_color(HOT if tck.get_text()=='CHST3' else INKBLUE)
    colors=[Y,C,P,R,B,'#658C6C','#50677A'];start=0
    st=f.add_axes([.109,.9,.862,.024]);st.axis('off');st.set(xlim=(-.5,71.5),ylim=(0,1))
    for k,((study,gg),color) in enumerate(zip(order.groupby('source',sort=False),colors)):
        n=len(gg);st.add_patch(Rectangle((start-.5,0),n,1,fc=color,ec='white',lw=.6))
        f.text(.109+.862*(start+.5*n)/72,.943,f'S{k+1} · {n}',ha='center',fontsize=5.8,color=INK)
        if start:a.axvline(start-.5,c='white',lw=1.4)
        start+=n
    aa=f.add_axes([.096,.378,.007,.510]);aa.axis('off');cc=[Y]*5+[C]*4+[R]+[P]*2+[B]*3+[G];aa.imshow(np.array([mpl.colors.to_rgb(c) for c in cc])[:,None,:],interpolation='nearest',aspect='auto')
    age=f.add_axes([.109,.342,.862,.025]);ages=np.asarray(order.age,float);agecm=LinearSegmentedColormap.from_list('donor_age',['#E9DCCA','#BA7464','#66375E']);mesh(age,ages[None,:],0,90,cmap=agecm)
    f.text(.099,.354,'Age',ha='right',va='center',fontsize=5.6,color=INKBLUE)
    for j in [genes.index('CHST3'),genes.index('ACAN')]:
        a.add_patch(Rectangle((-.5,j-.49),72,.98,fc='none',ec=HOT if genes[j]=='CHST3'else INKBLUE,lw=.60))
    scalebar(f,mpl.cm.ScalarMappable(norm=Normalize(0,90),cmap=agecm),[.78,.075,.17,.013],[0,45,90])
    f.text(.864,.105,'Age (y) · grey = NA',ha='center',fontsize=5.55,color=G)
    cb=f.colorbar(im,cax=f.add_axes([.78,.178,.17,.017]),orientation='horizontal',ticks=[-3,0,3]);cb.ax.tick_params(labelsize=5.7,length=.8,pad=.3)
    f.text(.864,.218,'Within-source z',ha='center',va='center',fontsize=6.05)
    # The selected cohort retains its native units and its biological replicates beside the atlas.
    a=f.add_axes([.13,.075,.48,.218]);w=t('Workbook RNA donor inputs').query("source=='GSE153066'")
    for i,g in enumerate(['CHST3','ACAN','COL2A1']):
        for j,(grp,color,mk) in enumerate([('CTL',B,'o'),('IDD',R,'D')]):
            v=w[(w.gene==g)&w.donor.str.startswith(grp)].sort_values('donor').expression.to_numpy();assert len(v)==7
            y=i+(-.18,.18)[j];a.hlines(y,np.percentile(v,25),np.percentile(v,75),color=color,lw=2.8,alpha=.35)
            a.scatter(v,y+np.linspace(-.09,.09,7),s=8.5,c=color,marker=mk,edgecolors='white',lw=.24)
    a.set(yticks=range(3),yticklabels=['CHST3','ACAN','COL2A1'],xlabel='S2 expression · log2(CPM + 1)',ylim=(2.54,-.56));a.tick_params(labelsize=5.6)
    f.text(.65,.27,'S2 · 7 + 7 donors',fontsize=6,color=INK);f.text(.65,.196,'●  Control',fontsize=5.9,color=B);f.text(.65,.13,'◆  IDD',fontsize=5.9,color=R)
