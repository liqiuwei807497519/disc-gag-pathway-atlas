from atlas_forms import *

def draw(p):
    d=t('Rat screen').copy();d['gene']=d.rat_symbol.fillna('').str.upper()
    genes=['SMAD3','B3GALT6','B3GAT3','COL2A1'];focus=d[d.gene.isin(genes)].set_index('gene').loc[genes]
    assert len(focus)==4
    f=panel(p,'k',focus,'Protein-group abundance contrasts in rat NP preparations after 200 kPa hydrostatic loading for 12 h. Symbols give limma log2 differences and whiskers the model-based 95% intervals. BH q values use the 5,912-group screen. The three exposed preparations shared one pressure event.')
    a=layer(f,[.22,.26,.53,.60]);a.axvline(0,ls='--',c=G,lw=.7)
    for i,(gene,r) in enumerate(focus.iterrows()):
        col=RED if r.logFC>0 else TEAL;a.hlines(i,r.ci_low,r.ci_high,color=col,lw=1.5);a.scatter(r.logFC,i,s=34,fc=col if r.q_value<.05 else 'white',ec=col,lw=.9,zorder=3)
        txt(f,.80,.73-.15*i,f'{r.q_value:.3f}',fontsize=6.5,color=col)
    a.set(xlim=(-1.7,1.2),ylim=(3.55,-.55),yticks=range(4),yticklabels=genes,xlabel='Load − control · log₂ LFQ')
    txt(f,.21,.89,'3 control  /  3 exposed',fontsize=6.2,weight='bold');txt(f,.78,.89,'BH q',fontsize=5.9,color=G)
    pe=t('Rat peptide effects');f=panel(p,'j',pe,'Distinct peptide groups supporting the focal rat protein measurements. Individual diamonds give fixed-offset peptide log2 differences; the grey guides identify the protein-group estimates where a unique estimate is available. Missing contrasts are retained in the source table. Peptides are nested measurements of the same preparations.')
    a=layer(f,[.21,.28,.73,.57]);names=sorted(pe.gene.unique());a.axvline(0,c=G,lw=.5,ls=':')
    for i,g in enumerate(names):
        v=pe.loc[pe.gene==g,'fixed_offset_median_difference'].dropna().sort_values();eff=d.loc[d.gene==g,'logFC']
        if len(eff)==1:a.vlines(eff.iloc[0],i-.39,i+.39,colors=INK,lw=1.5)
        if len(v):
            off=np.linspace(-.22,.22,len(v)) if len(v)>1 else [0]
            a.scatter(v,i+np.array(off),s=14,marker='D',c=RED if g=='SMAD3' else TEAL,ec='white',lw=.4)
    a.set(ylim=(len(names)-.5,-.5),yticks=range(len(names)),yticklabels=names,xlabel='Peptide log₂ difference');a.tick_params(labelsize=5.6)
    st=old(8,'f');z=t('Rat components').query('eligible==True');z=z[z.gene.isin(st.index)].copy()
    v=z.pivot(index='gene',columns='sample',values='log2_median_centered_gene_mean');v=v[sorted(v,key=lambda x:('Con' not in x,x))]
    f=panel(p,'f',v,'Individual preparation abundances for the two measured Golgi donor transporters. Columns give sample-median-centred log2 LFQ. The upper three cells within each column are controls and the lower three shared the pressure event.')
    a=layer(f,[.27,.26,.64,.56]);lim=max(.5,np.ceil(np.nanmax(abs(v))*2)/2);im=cells(a,v.T,list(v.index),['C1','C2','C3','L1','L2','L3'],(-lim,lim));a.axhline(2.5,c='white',lw=1.2);a.tick_params(labelsize=5.6);scalebar(f,im,[.34,.11,.44,.024],[-lim,lim],None)
    zz=old(8,'g');f=panel(p,'g',zz,'ER-processing components arranged by their archived processing step. Each point is one measured protein; the horizontal coordinate gives its preparation-level log2 contrast. The source table identifies every protein and step.')
    a=layer(f,[.17,.28,.78,.57]);steps=sorted(zz.primary_step.unique())
    for i,step in enumerate(steps):
        ss=zz[zz.primary_step==step].sort_values('delta');x=ss.delta.to_numpy()
        a.scatter(x,np.repeat(i,len(x)),s=14,c=np.where(x<0,TEAL,RED),ec='white',lw=.35)
    a.axvline(0,ls=':',c=G,lw=.6);a.set(ylim=(len(steps)-.5,-.5),yticks=[0,2,4,6,8],yticklabels=[steps[i]for i in [0,2,4,6,8]],xlabel='ER protein · Δlog₂ LFQ');a.tick_params(labelsize=5.6)
    z=t('Rat enrichment');chosen=old(8,'i').index;z=z.copy();z['highlight']=z.name.isin(chosen)
    f=panel(p,'i',z[['name','size','NES','padj','highlight']],'Five matrix pathways within the complete ranked-proteome enrichment results. The background gives all pathways with finite size and normalized enrichment score. Highlighted symbols identify the five ECM pathways. Pathway names, sizes, NES and adjusted P values are tabulated.')
    a=layer(f,[.23,.26,.69,.58]);q=z.dropna(subset=['size','NES']);a.scatter(q['size'],q.NES,c='#B1C6CA',s=4,alpha=.6,lw=0);h=q[q.highlight];a.scatter(h['size'],h.NES,c=np.where(h.NES>0,RED,TEAL),marker='D',s=25,ec=INK,lw=.55);a.axhline(0,c=G,lw=.5);a.set(xscale='log',xlabel='Pathway members',ylabel='NES');txt(f,.26,.9,'◆  ECM pathways',fontsize=5.8)
    v=t('Verified rank of 5912 rat protein groups');en=t('Rat enrichment').set_index('name');sets=[set(en.at[k,'leadingEdge'].split(';'))for k in ['Glycosaminoglycan metabolism','Chondroitin sulfate/dermatan sulfate metabolism']]
    q=v[['accession','symbol','moderated_t']].copy();q['rank']=q.moderated_t.rank(method='first',ascending=False).astype(int);q=q[q.accession.isin(sets[0]|sets[1])].copy();q['GAG']=q.accession.isin(sets[0]);q['CS_DS']=q.accession.isin(sets[1])
    assert q.accession.nunique()==len(sets[0]|sets[1])
    f=panel(p,'n',q,'Positions of individual leading-edge proteins on the complete rat proteome ranking. Two source pathways are shown as aligned strips on the same rank scale. Shared members carry the same rank in both strips. A low rank number indicates a higher moderated statistic.')
    a=layer(f,[.18,.27,.72,.52])
    for i,col in enumerate(['GAG','CS_DS']):
        vals=q[q[col]];a.hlines(i,1,len(v),colors='#C3D0D2',lw=1);a.scatter(vals['rank'],np.repeat(i,len(vals)),c=np.where(vals.GAG&vals.CS_DS,RED,TEAL),marker='|',s=85,lw=1.2)
    a.set(yticks=[0,1],yticklabels=['GAG','CS'],ylim=(1.48,-.48),xticks=[1,len(v)],xticklabels=['1',f'{len(v):,}'],xlabel='Proteome rank');a.spines[:].set_visible(False);a.tick_params(length=0,labelsize=5.6);txt(f,.21,.87,'Shared',color=RED,fontsize=5.6)

