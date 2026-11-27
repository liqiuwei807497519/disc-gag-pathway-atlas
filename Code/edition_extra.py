"""Panels for anatomical measurement, assay specificity and conditional dynamics."""
import numpy as np,pandas as pd,json
from edition_panels import read,write,ED,SRC,TEAL,BLUE,PINK,GREY,LIGHT,INK
from matplotlib.patches import Rectangle
def more(tag,f,a):
    pa='Pathway atlas/'; age='Age and turnover/'
    if tag=='S1n':
        prot=json.loads((ED/'CHST3 UniProt.json').read_text('utf8'));seq=prot['sequence']['value']
        w=read('Workbook Focal human peptides').query("gene=='CHST3' and direct_MS2==True and zone=='NP'").copy()
        rows=[]
        for r in w.itertuples():
            start=seq.find(r.sequence)+1
            if start and seq.count(r.sequence)==1:rows.append([r.donor,r.level,r.sequence,start,start+len(r.sequence)-1])
        d=pd.DataFrame(rows,columns=['spine','level','peptide','first_aa','last_aa']).drop_duplicates()
        dom=[x for x in prot['features'] if x['type']=='Transmembrane'][0];left=dom['location']['start']['value'];right=dom['location']['end']['value'];a.axvspan(left,right,color=LIGHT);labs=[]
        for i,((sp,lv),z) in enumerate(d.groupby(['spine','level'])):
            labs.append(('59y' if sp=='aged' else '16y')+' '+lv);a.hlines([i]*len(z),z.first_aa,z.last_aa,color=BLUE if sp=='aged' else TEAL,lw=2.4)
        a.set(yticks=range(len(labs)),yticklabels=labs,xlim=(0,len(seq)),xlabel='CHST3 residue (UniProt Q7LGC8); shaded = transmembrane')
        cap='Direct MS/MS peptides mapped uniquely to the human CHST3 sequence in the central NP profiles. Grey denotes the curated transmembrane segment. No catalytic boundary was inferred.'
    elif tag=='S2n':
        z=read('Expanded inputs/donor metadata');d=z.groupby(['cohort','platform']).agg(profiles=('donor','size'),age_known=('age','count'),sex_recorded=('sex',lambda x:(x.notna()&~x.astype(str).str.lower().isin(['unknown','na','nr','not reported','unavailable','missing','nan'])).sum()),depth_recorded=('library_size','count')).reset_index()
        a.remove();a=f.add_axes([.21,.29,.72,.53]);vals=d[['profiles','age_known','sex_recorded','depth_recorded']].to_numpy()
        a.imshow(vals.T,aspect='auto',cmap='BuGn');a.set(xticks=range(len(d)),xticklabels=[s.replace('GSE','G').replace('PRJCA','P').replace('CNP000','C') for s in d.cohort],yticks=range(4),yticklabels=['Profiles','Age','Sex','Depth'])
        for (y,x),v in np.ndenumerate(vals.T):a.text(x,y,str(v),ha='center',va='center',fontsize=6,color='white' if v>11 else INK)
        cap='Coverage of recorded donor metadata across the seven source series in the RNA analysis. The source data retain platform and the number with recorded age, sex and library size. Counts refer to profiles within source.'
    elif tag in ('S3m','S8m','9p'):
        a.remove();a=f.add_axes([.035,.09,.94,.71]);a.axis('off')
        if tag=='S3m':
            labels=['Core Ser','Xyl–Ser','Gal–Xyl','Gal–Gal–Xyl','GlcA–Gal–Gal–Xyl']; notes=['','XYLT1/2','B4GALT7','B3GALT6','B3GAT3']
            cap='Linker assembly on serine. FAM20B phosphorylates linker xylose after the first galactose is available. Phosphorylation and removal of phosphate are regulatory reactions, distinct from these four sugar additions.'
        elif tag=='S8m':
            labels=['J → U','γU(1−p) → X₄','γUp → X₆','Loss from X₄, X₆'];notes=['Precursor supply','4S production','6S production','k₄X₄ and k₆X₆'];cap='Three-pool model. Precursor U receives input J and exits at rate γU. Fraction p enters X₆, the remainder enters X₄. Each product has first-order loss.'
        else:
            labels=['50–89 years','FUT8  /  CHST3','Cartilage-matrix NP','6S ↑   4S ↑↑','Supply and loss'];notes=['67% of net case growth','Blood  /  synovial QTL','Six NP cohorts positive','Lower 6S:4S at L2/3','Conditional steady state'];cap='Cross-scale synthesis. Population burden motivates the tissue question. QTL and NP-cell observations come from distinct cohorts. The measured regional products constrain supply when regional loss constants are shared.'
        d=pd.DataFrame(dict(node=labels,annotation=notes));n=len(d)
        for i,(u,v) in enumerate(zip(labels,notes)):
            x=(i+.5)/n;c=[PINK,BLUE,TEAL,PINK,INK][i];a.plot([(i+.08)/n,(i+.92)/n],[.81,.81],color=c,lw=2.4);a.text(x,.55,u,ha='center',weight='bold',fontsize=6.7);a.text(x,.20,v,ha='center',fontsize=5.8,color=INK)
        if tag=='S3m':a.text(.50,-.025,'FAM20B  ·  xylose 2-O-phosphorylation',ha='center',fontsize=5.8,color=TEAL)
        a.set(xlim=(0,1),ylim=(-.1,1))
    elif tag=='S5m':
        w=read('Workbook Human spatial LFQ').set_index(['accession','gene'])
        sums=np.log2(np.exp2(w).sum());m=read('Workbook Human anatomical samples').set_index('run')
        d=pd.DataFrame({'log2_summed_LFQ':sums,'percent_unquantified':100*w.isna().mean()}).join(m[['donor','level','zone']]).reset_index(names='run')
        for sp,z in d.groupby('donor'):
            a.scatter(z.log2_summed_LFQ,z.percent_unquantified,c=TEAL if sp=='aged' else BLUE,marker='s' if sp=='aged' else 'o',s=12,alpha=.7,label='59 y' if sp=='aged' else '16 y')
        a.set(xlabel='log₂ summed LFQ per anatomical site',ylabel='Unquantified (%)');a.legend(fontsize=6,ncol=2)
        cap='Acquisition-level summed linear-scale LFQ and percentage of unquantified protein groups in the 2,974-group human spatial matrix. The 66 acquisitions represent eleven anatomical positions at three levels in two spines.'
    elif tag=='S6m':
        w=read('Edition/NP accessibility near CHST3');pos=72009234;d=w.copy();d['rs4148941_GRCh38_1based']=pos
        utr=(72008472,72013558)
        a.hlines(0,*utr,color=TEAL,lw=4)
        for r in w.itertuples():a.hlines(1,r.start+1,r.end,color=BLUE,lw=4)
        a.axvline(pos,c=PINK,lw=1);a.set_xlim(72007500,72014000);a.set(yticks=[0,1],yticklabels=['CHST3 3′ UTR','NP ATAC peaks'],xticks=[72008000,72010000,72012000,72014000],xticklabels=['72.008','72.010','72.012','72.014'],xlabel='Chr 10 · GRCh38 (Mb)')
        f.text(.39,.87,'rs4148941  ·  four peak lists',color=PINK,fontsize=6.5,weight='bold')
        q=ED/'CHST3 21bp hg38.json'
        if q.exists():
            seq=json.loads(q.read_text())['dna'].upper();assert len(seq)==21 and seq[10]=='C';d['forward_reference_21bp']=seq
            seed='UCACAGG';target=seed.translate(str.maketrans('AUCG','TAGC'))[::-1];allele_a=seq[:10]+'A'+seq[11:];ix=allele_a.index(target);assert ix<=10<ix+7
            d['MIMAT0002877_seed_5to3']=seed;d['A_target_5to3']=target;d['C_target_5to3']=seq[ix:ix+7];d['seed_first_GRCh38']=pos-10+ix;d['seed_last_GRCh38']=pos-10+ix+6
            f.text(.70,.79,'CHST3 A  5′  '+target.replace('T','U')+'  3′',fontsize=5.8,color=PINK,ha='center',fontfamily='DejaVu Sans Mono')
            f.text(.70,.65,'miR seed  3′  '+seed[::-1]+'  5′',fontsize=5.8,color=INK,ha='center',fontfamily='DejaVu Sans Mono')
        cap='Canonical CHST3 3′ UTR and the overlapping peak interval from four human NP ATAC source lists. rs4148941 is shown on the forward GRCh38 reference. The illustrated complementarity uses mature miR-513a-5p positions 2–8 (miRBase MIMAT0002877). Song et al., Figure 2E–G, separately tested the allele-dependent reporter response. DNA accessibility does not measure RNA binding.'
    elif tag=='S7m':
        from numpy.linalg import svd
        w=read('Edition/Rat preparation PCA input') if (ED/'Rat preparation PCA input.tsv').is_file() else read('Rat components').query('eligible==True').pivot_table(index='gene',columns='sample',values='log2_median_centered_gene_mean').reset_index()
        w=w.set_index(w.columns[0]);w=w.apply(pd.to_numeric,errors='coerce').dropna(axis=0);m=w.to_numpy().T.copy();m-=m.mean(axis=0)
        u,sv,v=svd(m,full_matrices=False);scores=u[:,:2]*sv[:2];expl=100*sv**2/(sv**2).sum()
        d=pd.DataFrame({'sample':w.columns,'PC1':scores[:,0],'PC2':scores[:,1],'proteins':len(w),'PC1_pct':expl[0],'PC2_pct':expl[1]})
        a.remove();a=f.add_axes([.13,.29,.37,.54]);b=f.add_axes([.61,.23,.31,.65])
        for i,r in d.iterrows():
            c=TEAL if 'con' in r['sample'].lower() else PINK;a.scatter(r.PC1,r.PC2,c=c,s=19);a.annotate(str(i+1),(r.PC1,r.PC2),xytext=(2,1),textcoords='offset points',fontsize=5.6)
        a.set(xlabel=f'PC1 ({expl[0]:.0f}%)',ylabel=f'PC2 ({expl[1]:.0f}%)')
        corr=np.corrcoef(w.to_numpy().T);b.imshow(corr,aspect='auto',vmin=0,vmax=1,cmap='BuGn');b.set(xticks=range(6),xticklabels=range(1,7),yticks=range(6),yticklabels=range(1,7));d[[f'correlation_with_{x}' for x in w.columns]]=corr
        cap=f'Preparation PCA and sample correlations across {len(w)} complete protein profiles. Numbers index the samples in source data. Three loaded preparations shared one pressure event.'
    elif tag=='S9o':
        v=read(pa+'Pathway gene association');w=v[v.R13_Bonferroni169<.05] if v.R13_Bonferroni169.dtype!=bool else v[v.R13_Bonferroni169]
        w=v[v.R13_P<.05/169].sort_values('R13_P');g=w.gene.tolist();p=read(pa+'Tissue specific prioritization');cell=read(pa+'Functional node expression').query("state=='Matrix cartilage' and cohort!='PRJCA014236'");lfq=read('Workbook Human spatial LFQ');cols=[x for x in lfq if x.endswith(' np')]
        rows=[]
        for gene in g:
            z=p[p.gene==gene];dcell=cell[cell.gene==gene].groupby('cohort').difference.mean();site=lfq[lfq.gene.eq(gene)][cols]
            rows.append([gene,-np.log10(w[w.gene==gene].R13_P.iloc[0]),z.q_SMR_tested.min(),int(z.HEIDI_consistent.sum()) if z.p_HEIDI.notna().any() else np.nan,z.H4.max(),dcell.gt(0).sum() if len(dcell) else np.nan,int(site.notna().any().sum()) if len(site) else np.nan])
        d=pd.DataFrame(rows,columns=['gene','minus_log10_P','min_SMR_q','HEIDI_consistent_contexts','maximum_H4','NP_positive_series','central_NP_sites_detected']);num=d.iloc[:,1:].values.astype(float)
        # Presence of a primary signal is separate from test availability and measurement count.
        bx=np.zeros_like(num);bx[:,0]=num[:,0]/max(num[:,0]);bx[:,1]=-np.log10(np.maximum(num[:,1],1e-15))/7;bx[:,2]=num[:,2]/8;bx[:,3]=num[:,3];bx[:,4:]=num[:,4:]/6;bx[~np.isfinite(num)]=np.nan
        a.imshow(bx.T,vmin=0,vmax=1,cmap='BuGn',aspect='auto');a.set(xticks=range(len(g)),xticklabels=g,yticks=range(6),yticklabels=['Gene P','SMR q','HEIDI contexts','Regional H4','RNA series','NP sites'])
        for (j,i),x in np.ndenumerate(num):
            if np.isfinite(x):a.text(j,i,('%.1g'%x if i in [0,1,3] else str(int(x))),ha='center',va='center',fontsize=5.5,color='white' if bx[j,i]>.55 else INK)
        cap='Eight pathway-associated gene regions resolved by assay. Columns retain different units and denominators. QTL minima and maxima can occur in different tissues. Empty cells indicate missing measurements. The RNA column gives the number of positive NP series and protein counts central sites.'
    else: raise KeyError(tag)
    return write(tag,d),cap

