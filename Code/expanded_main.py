from expanded_tools import *
from population import D,country,age
def run(p):
    n=p.n
    if n==1:
        age_rows=D.query("table_kind=='age' and sex=='Both' and metric=='Prevalence' and geography_level=='SDI_group'");pick=[]
        for name,v in age_rows.groupby('location'):
            pick.append([name,v.loc[v.n2023.idxmax(),'age_start'],v.loc[v.r2023.idxmax(),'age_start']])
        m=pd.DataFrame(pick,columns=['SDI','Cases','Rate']).set_index('SDI').reindex(['Low SDI','Low-middle SDI','Middle SDI','High-middle SDI','High SDI'])
        a=panel(p,'m',m,'Age-band starts at the highest prevalent-case count and the highest age-specific prevalence in each SDI stratum, both sexes, 2023.','Archived population endpoint workbooks.');paired(a,m,'Peak age-band start (y)')
        groups=[];cs=country()
        for sx,col in [('Female',R),('Male',B)]:
            v=country(sx);top=v.n2023.nlargest(10).index;groups.append([sx,100*v.loc[top,'n2023'].sum()/v.n2023.sum(),len(set(top)&set(cs.n2023.nlargest(10).index))])
        m=pd.DataFrame(groups,columns=['Sex','Top ten share (%)','Shared with both-sex ten']).set_index('Sex')
        a=panel(p,'n',m,'Share of national cases in the ten largest caseloads ranked separately for each sex. Labels show how many of those locations also occur in the both-sex top ten.','Archived national prevalence counts.');a.barh([0,1],m.iloc[:,0],color=[R,B],height=.52)
        for i,q in enumerate(m.itertuples()):a.text(2,i,f'{q[1]:.1f}% · {q[2]}/10 shared',va='center',color='white',fontsize=6.1)
        a.set(yticks=[0,1],yticklabels=m.index,xlabel='Share of summed national cases (%)')
    elif n==2:
        d=D.query("table_kind=='region' and geography_level=='SDI_group' and sex=='Both' and metric=='Prevalence'").set_index('location').reindex(['Low SDI','Low-middle SDI','Middle SDI','High-middle SDI','High SDI'])
        v=d.n2023-d.n1990;v=100*v/v.sum();a=panel(p,'m',v.rename('fraction_of_summed_stratum_increases_pct'),'Share of the summed increase in prevalent cases across the five SDI strata. Each contribution uses the archived 1990 and 2023 count endpoints.','Archived population endpoints.');stick(a,v,'Net case increase (%)')
        z=[]
        for sx in ['Both','Female','Male']:
            for mtr in ['Prevalence','DALY']:
                v=age(sx,mtr)
                z.append([sx+' · '+('cases'if mtr=='Prevalence'else'DALYs'),*[100*v.loc[v.index>=65,'n'+str(yr)].sum()/v['n'+str(yr)].sum() for yr in [1990,2023]]])
        m=pd.DataFrame(z,columns=['group','1990','2023']).set_index('group');a=panel(p,'n',m,'Share of the 19 age-band counts contributed by ages 65 and older, for prevalence and DALYs within each sex and year.','Archived global age-band tables.');paired(a,m,'Burden at age ≥65 (%)')
    elif n==3:
        d=t('FG members');a=panel(p,'m',d[['source_cs_id','v','maf','beta','cs_specific_prob']],'Minor allele frequency, absolute Finnish log-odds estimate and component-specific posterior probability for the 1,606 retained credible-set membership records.','FinnGen R13 M13_INTERVERTEB fine mapping.');sc=a.scatter(d.maf,abs(d.beta),s=3+12*d.cs_specific_prob,c=d.cs_specific_prob,cmap=SEA,lw=.15,ec='#69838B',alpha=.70,rasterized=True);a.set(xlabel='Minor allele frequency',ylabel='|FinnGen log OR|');cb=a.figure.colorbar(sc,ax=a,pad=.025,fraction=.04);cb.set_label('PIP',fontsize=5.6)
        with np.load(SRC/'FIN reference dosages.npz') as f:
            keys=list(f['keys']);u=f['dosages'][keys.index('10:72009234:C:A')];v=f['dosages'][keys.index('10:71991935:G:GA')]
        m=pd.crosstab(pd.Series(u,name='rs4148941 A'),pd.Series(v,name='insertion GA')).reindex(index=[0,1,2],columns=[0,1,2],fill_value=0);assert m.sum().sum()==99
        a=panel(p,'n',m,'Joint unphased allele dosages for rs4148941-A and the distinct G-to-GA insertion across the 99 Finnish reference individuals. Cells count people.','1000 Genomes FIN reference dosage file.');a.imshow(m,cmap=SEA,aspect='auto');clean(a);a.set(xticks=[0,1,2],yticks=[0,1,2],xlabel='Insertion GA dosage',ylabel='rs4148941 A')
        for i,j in np.ndindex(m.shape):a.text(j,i,str(m.iat[i,j]),ha='center',va='center',fontsize=6.6,color='white'if m.iat[i,j]>.55*m.to_numpy().max()else INK)
    elif n==4:
        d=t('NP feature counts').copy()
        # Equal-frequency depth bands, ties broken by frozen cell ID.
        d=d.sort_values(['donor_id','UMI','cell']);d['quartile']=d.groupby('donor_id').cumcount()/d.groupby('donor_id').cell.transform('size');d['quartile']=(d.quartile*4).astype(int)+1
        d['both']=(d.CHST3>0)&(d.ACAN>0);m=d.pivot_table(index='donor_id',columns='quartile',values='both',aggfunc='mean')*100
        a=panel(p,'l',m,'Double-detection percentage by within-donor library-depth quartile in the eleven dissected NP donors. Cells are ordered by UMI count, with source cell ID resolving ties.','GSE230809 raw feature counts.');matplot(a,m.T,'CHST3+ ACAN+ cells (%)',cmap=SEA,rotate=45);a.set_ylabel('Depth quartile')
        v=t('Atlas A').groupby(['donor','group','historical_operational_label']).size().unstack(fill_value=0);v=v.div(v.sum(axis=1),axis=0)*100;sel=['NP_lineage','Inflammatory_Macrophages','Neutrophils'];v=v[sel].rename(columns={'NP_lineage':'NP','Inflammatory_Macrophages':'Mac.','Neutrophils':'Neut.'});m=v.groupby(level='group').median().T
        a=panel(p,'m',v,'Median within-donor fractions of NP-lineage cells, inflammatory macrophages and neutrophils in each clinical group. Each of the 16 atlas donors contributes once.','GSE153066 atlas.');paired(a,m,'Median donor fraction (%)')
        d=ext('CHST3 state profiles');d=d.assign(log=np.log2(1+d.CHST3_CPM));d['center']=d.log-d.groupby(['cohort','donor']).log.transform('mean');m=d.pivot_table(index='bin',columns='cohort',values='center',aggfunc='median')
        a=panel(p,'n',d[['cohort','donor','bin','center']],'CHST3 expression along five pre-existing source matrix-state bins in 28 donors across three series. Lines are cohort medians after within-donor centring. Bin order is an expression-state gradient.','Archived human NP donor-bin reanalysis.');lines(a,m,'Centred log2 CPM+1','State bin')
    elif n==5:
        sites=ordered_sites();r=t('Workbook Human spatial LFQ').query("gene=='CHST3'").iloc[0];d=sites.assign(signal=r.reindex(sites.index).astype(float)).query("zone=='OAF'");q=d.pivot(index=['donor','level'],columns='direction',values='signal');m=pd.DataFrame({'Left − right':q.Left-q.Right,'Anterior − posterior':q.Anterior-q.Posterior});m.index=[('Y'if i=='young'else'O')+' '+v for i,v in m.index]
        a=panel(p,'m',m,'Within-level directional CHST3 abundance contrasts in outer AF, shown per spine and lumbar level. A missing direction precludes that contrast.','DIPPER PXD017740.');paired(a,m,'Directional log2 LFQ difference')
        d=t('DIPPER six spatial entries').query("gene=='CHST3'").copy();d['confirmation']=np.where(d.n_direct_unique>0,'Direct','No direct');z=d.pivot_table(index='zone',columns='confirmation',values='log2_LFQ',aggfunc='median').reindex(index=['OAF','IAF','NP/IAF','NP'],columns=['Direct','No direct'])
        a=panel(p,'n',d,'Median CHST3 LFQ by anatomical compartment for sites with or without a directly identified sequence in the deposited records. Empty cells have no eligible quantitative site.','DIPPER site-level protein and peptide data.');paired(a,z,'Median CHST3 log2 LFQ')
    elif n==6:
        d=t('Gurr matched levels').set_index('level');m=d[['total_nmol_mg_dry_NP_over_AF','cs6_mol_pct_NP_over_AF','cs6_nmol_mg_NP_over_AF']].dropna();m=np.log2(m);m.columns=['Pool size','6S molar fraction','6S per dry mass'];assert np.allclose(m.iloc[:,0]+m.iloc[:,1],m.iloc[:,2])
        a=panel(p,'n',m,'Multiplicative decomposition of mono-6S enrichment at seven complete levels of the same spine. On the log2 scale, enrichment of the total pool plus the difference in molar fraction equals enrichment of mono-6S amount.','Gurr et al., Table 4.');x=np.arange(len(m));a.bar(x-.20,m.iloc[:,0],width=.31,color=OCEAN,label='Pool');a.bar(x+.15,m.iloc[:,1],width=.31,color=AMBER,label='6S fraction');a.scatter(x,m.iloc[:,2],marker='D',c=HOT,s=16,label='6S amount');a.axhline(0,c=G,lw=.5);a.set_xticks(x,m.index);a.set_ylabel('NP / AF (log2)');minileg(a,ncol=3,fontsize=5.55)
    elif n==7:
        d=ext('initiator retention');sub=d.query('concentration_uM==100');m=sub.pivot(index='variant',columns='enzyme',values='retention_percent')
        a=panel(p,'m',sub,'Retention of activity on three altered core-peptide acceptors at 100 µM, relative to the corresponding parent peptide for EXTL3 and CSGALNACT2. Ratios compare source means.','Sammon et al., 10.1038/s41467-023-42236-z.');paired(a,m,'Parent peptide activity (%)')
        d=ext('polymerase complementation');seq=['WT cells','dKO','WT rescue','Site 1','Site 2','Site 3','Site 4'];d=d.assign(order=d.groupby('family').cumcount());m=d.pivot(index='order',columns='family',values='mean_percent_WT').reindex(range(7));m.index=seq
        a=panel(p,'n',d,'CHSY1- and CHSY3-family rescue in catalytic double-knockout cells. Each family retains its WT cell, dKO, WT rescue and four catalytic-site constructs in source order. Points compare the means of three source experiments.','Structural basis for human chondroitin sulfate chain polymerization, 10.1038/s41467-025-66787-5, Fig. 6.');paired(a,m,'Cellular rescue (% WT)')
    elif n==8:
        d=ext('Rat within-sample ratios');v=d.pivot(index=['sample','condition'],columns='contrast',values='log2_ratio_from_normalized');v=v-v.loc[v.index.get_level_values('condition')=='Control'].mean();v.columns=[g.replace('_vs_',' / ')for g in v.columns]
        a=panel(p,'m',v,'Within-preparation differences in log2 abundance between linker enzymes and between SMAD3 and COL2A1, centred on the control-group mean for each pair. LFQ contrasts are relative indices.','Author rat NP proteome, 200 kPa for 12 h, one shared loading event.');v.index=v.index.get_level_values('sample').str.replace('NP-','');matplot(a,v.T,'Control-centred log2 balance',cmap=BAL,rotate=0)
        d=t('Rat enrichment');keys=['Glycosaminoglycan metabolism','Chondroitin sulfate/dermatan sulfate metabolism'];m=d[d.name.isin(keys)].set_index('name');sets=[set(m.at[k,'leadingEdge'].split(';')) for k in keys];s=pd.Series([len(sets[0]-sets[1]),len(sets[0]&sets[1]),len(sets[1]-sets[0])],index=['GAG only','Shared','CS/DS only'])
        a=panel(p,'n',pd.DataFrame({k:[v in u for v in sorted(set.union(*sets))]for k,u in zip(keys,sets)},index=sorted(set.union(*sets))),'Overlap of the two source leading edges on the same rat protein ranking. Each accession contributes once per set.','Author rat proteome and original Reactome enrichment.');stick(a,s,'Leading-edge proteins',colors=[B,HOT,C])
    else:
        d=t('GAG partner map').drop_duplicates(['gene','ligand']);u=d.groupby('gene').ligand.nunique().rename('recorded_ligands');m=d.drop_duplicates('gene').set_index('gene')[['young_NP_minus_OAF','older_NP_minus_OAF']].join(u);q=m.groupby('recorded_ligands').median();q.columns=['16 y','59 y']
        a=panel(p,'l',m,'Median NP-minus-outer-AF protein gradients stratified by the number of distinct retained ligand classes per protein. Ligand breadth reflects the recorded database associations.','MatrixDB and DIPPER.');paired(a,q,'Median NP − outer AF (log2)');a.set_ylabel('Ligand classes')
        d=pd.read_csv(SRC/'Panel values/Figure 9g.tsv',sep='\t');a=panel(p,'m',d[['enzyme','substrate','Km','Vmax']],'Apparent Km and Vmax for the four substrates at pH 4.0. Each point is one reported substrate–enzyme estimate.','Honda et al., Tables 1–2, 10.3390/biom2040549.')
        for g,v in d.groupby('enzyme'):a.scatter(v.Km,v.Vmax,s=18,marker='o'if g=='HYAL1'else'D',label=g)
        a.set(yscale='log',xlabel='Apparent Km (mM)',ylabel='Vmax (pmol/min)');minileg(a,fontsize=5.5)
        d=t('GAG partner map');lig=['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate'];edges=d[d.ligand.isin(lig)].drop_duplicates(['ligand','gene']);u=edges.groupby('gene').ligand.nunique();names=u[u==3].index;rat=t('Rat screen');rat=rat[rat.rat_symbol.str.upper().isin(names)];m=rat.set_index('rat_symbol')[['logFC','ci_low','ci_high','q_value']];a=panel(p,'n',m,'Rat load contrasts for measured orthologous symbols among the proteins linked to all three CS-A, DS and HS ligand classes. This joins distinct systems by gene symbol. Whiskers are the source protein-group intervals.','MatrixDB, DIPPER and author rat NP proteome.');a.errorbar(m.logFC,range(len(m)),xerr=[m.logFC-m.ci_low,m.ci_high-m.logFC],fmt='o',ms=3,c=C,capsize=2);a.set_yticks(range(len(m)),m.index);a.axvline(0,c=G,lw=.55,ls=':');a.set_xlabel('Rat load − control (log2)')

