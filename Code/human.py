from studio import *
Band = Extra
def genetics():
    p=Band(3,7,["aab","cde"],88)
    fg=table("FG members");d=fg.groupby("source_cs_id").agg(size=("v","size"),top=("cs_specific_prob","max"))
    a=p.panel("a","Resolution of 48 credible sets",d,"Each point is a FinnGen component. Set size and the largest member posterior summarize how sharply each association localizes.")
    a.scatter(d['size'],d.top,c=d.top,cmap=SEQ,s=18,edgecolors=INK,lw=.25);a.set(xscale="log",xlabel="Members per credible set",ylabel="Largest member PIP")
    classes=fg.most_severe.replace({"intron_variant":"Intronic","intergenic_variant":"Intergenic","3_prime_UTR_variant":"3′ UTR","regulatory_region_variant":"Regulatory"});classes=classes.where(classes.isin(["Intronic","Intergenic","3′ UTR","Regulatory"]),"Other")
    mass=fg.groupby(classes).cs_specific_prob.sum().sort_values()
    a=p.panel("b","Variant consequence",mass,"Summed component-specific posterior mass grouped by the recorded most severe consequence across the 48 components.")
    a.barh(mass.index,mass,color=C);a.set_xlabel("Sum of member PIPs")
    gene=table("Gene body tests").query("window=='body' and gene in ['CHST3','B3GAT3','B3GALT6','ACAN','SMAD3']")
    mat=gene.pivot(index="gene",columns="cohort",values="P").reindex(columns=["FinnGen","MVP","MVP degeneration","MVP displacement"]);mat.columns=["FG","MVP","Deg.","Displ."]
    a=p.panel("c","Matrix gene associations",mat,"Unadjusted gene-body association P values in four phenotypes; colour shows −log10(P), with full P and family-adjusted q in the source table.")
    heat(a,-np.log10(mat),limit=(0,14),cmap=SEQ,label="−log10 P")
    b=pd.Series([.916,.962],index=["Disc disorder","Dorsalgia"])
    a=p.panel("d","CHST3 and pain diagnoses",b,"Published CHST3 rs1871452-T odds ratios for diagnosed disc disorder and dorsalgia (Bjornsdottir et al.). One cohort framework yields two endpoint estimates.")
    a.scatter(b,b.index,c=[C,R],s=22);a.axvline(1,c=G,ls=":");a.set(xlabel="Odds ratio per T allele",xlim=(.89,1.012))
    detail=fg.assign(peak=fg.np_eligible_peak_count.gt(0)).groupby("peak").agg(variants=("v","size"),mass=("cs_specific_prob","sum"));detail.index=["Outside","Inside"] if list(detail.index)==[False,True] else detail.index
    a=p.panel("e","NP-accessible variant mass",detail,"Posterior mass within versus outside the eligible NP accessibility intervals, summed over credible-set memberships.")
    a.bar(detail.index,detail.mass,color=[G,C]);a.set_ylabel("Summed member PIP")
    p.finish()
def cells():
    p=Band(4,6,["abc","dde"],90)
    bulk=table("Paired human RNA donors"); sw=table("Dissected NP AF pseudobulk").pivot(index=["donor","gene"],columns="tissue",values="log2CPM1")
    if 'NP' not in sw:raise ValueError(sw.columns)
    sw["difference"]=sw.NP-sw.AF
    dip=table("DIPPER paired RNA donor values")
    ds={"Array":bulk.query("gene=='CHST3'").NP_minus_AF,"Dissected":sw.xs("CHST3",level="gene").difference,"DIPPER":dip.query("gene=='CHST3'").median_probe_difference}
    df=pd.concat({k:pd.Series(v.to_numpy()) for k,v in ds.items()},axis=1)
    a=p.panel("a","Paired compartment RNA",df,"CHST3 NP minus AF for each donor in the paired array, dissected single-cell and DIPPER transcript datasets. Horizontal bars are cohort medians. Values retain each platform’s log scale.");strip(a,ds,"NP − AF (log scale)")
    scores=table("Donor contrasts");modules=["Linker assembly","CS/DS synthesis","HS synthesis","Sulfation","GAG degradation"]
    m=scores[scores.feature.isin(modules)].pivot(index="feature",columns="cohort",values="difference");m.columns=[str(s).replace("GSE","") for s in m.columns]
    a=p.panel("b","Degeneration and GAG programs",m,"Source-defined disease-minus-control module contrasts, calculated from donor profiles in two cohorts. Colour shows the native score difference.");heat(a,m,label="Score Δ")
    pb=sw.difference.unstack("gene");m=pb[[x for x in ["PAPSS1","PAPSS2","B3GAT3","ACAN"] if x in pb]].median()
    a=p.panel("c","Sulfate supply and assembly",pb,"Median NP-minus-AF pseudobulk RNA across the 11 dissected donors for PAPS synthesis, linker assembly and aggrecan.");dots(a,m,"Median log₂ contrast")
    rank=table("Human donor correlations");keep=["ACAN","COL2A1","SOX9","MMP3","MMP13","ADAMTS4","ADAMTS5"];mat=rank[rank.endpoint.isin(keep)].pivot(index="cohort",columns="endpoint",values="spearman_r").reindex(columns=keep);mat.index=[x.replace("GSE","G").replace("PRJCA","P").replace("CNP","C") for x in mat.index]
    a=p.panel("d","Matrix synthesis and turnover across cohorts",mat,"CHST3 rank correlations with seven synthesis and turnover genes across human NP cohorts. Each coefficient uses one observation per eligible donor. Grey cells lack an eligible estimate.");heat(a,mat,limit=1,label="Spearman ρ")
    obs=table("NP joint transcript detection").set_index("donor"); exp=obs.CHST3_positive*obs.ACAN_positive/obs.cells; obs=obs.assign(expected=exp,ratio=obs.double_positive/exp)
    a=p.panel("e","Joint detection by donor",obs,"Observed double-positive cells divided by the expectation from the two marginal detection fractions within each donor. Unity is the independence reference; sequencing depth can affect this descriptive ratio.")
    a.scatter(range(1,len(obs)+1),obs.ratio,c=C,s=15);a.axhline(1,c=G,ls=":");a.set(xlabel="Dissected NP donor",ylabel="Observed / expected")
    p.finish()
def collagen():
    lf=table("Workbook Human spatial LFQ").set_index(["accession","gene"])
    sites=table("Workbook Human anatomical samples").set_index("run")
    cols=sites.index.intersection(lf.columns);assert len(cols)==66
    x=lf[cols].astype(float)
    # Values are already log2 LFQ. Column shifts below are relative-reference sensitivity analyses.
    assert 6<x.stack().median()<60
    skip=["COL1A1","COL1A2","COL2A1","COL3A1"]; keep=~x.index.get_level_values("gene").isin(skip)
    comp=x.xs("CHST3",level="gene");assert len(comp)==1
    target=comp.iloc[0]; out=[]
    for name,sub in [("Deposited",x),("All ref.",x),("Non-COL ref.",x[keep])]:
        value=target if name=="Deposited" else target-sub.median(axis=0)
        for (don,lev),g in sites.groupby(["donor","level"]):
            vv=value.reindex(g.index);npv=vv[g.zone=="NP"].dropna();outer=vv[g.zone=="OAF"].dropna()
            if len(npv) and len(outer):out.append((don,lev,name,npv.median()-outer.median()))
    return pd.DataFrame(out,columns=["spine","level","reference","delta"])
def spatial():
    p=Band(5,7,["aab","cde"],90)
    d=collagen();mat=d.pivot(index=["spine","level"],columns="reference",values="delta")[["Deposited","All ref.","Non-COL ref."]]
    a=p.panel("a","Central enrichment under alternate references",d,"Within-level central NP minus outer-AF CHST3, from deposited log₂ LFQ and after re-centring each site on its median protein or its median excluding COL1A1, COL1A2, COL2A1 and COL3A1. Each line is one level within one of two spines.")
    for (sp,lev),v in mat.iterrows():a.plot(range(3),v,".-",c=C if sp=="young" else R,alpha=.8)
    a.axhline(0,c=G,ls=":");a.set_xticks(range(3),["Deposited","All proteins","Exclude 4 collagens"]);a.set_ylabel("NP − outer AF (log₂)")
    back=table("Protein background contrasts");b=back[back.eligible==True]
    a=p.panel("b","Two-spine protein gradients",b[["accession","young_median","older_median","gene"]],"Protein-wise median anatomical contrasts in the young and older spines; CHST3 is highlighted.")
    a.scatter(b.young_median,b.older_median,s=3,c=G,alpha=.33,rasterized=True);f=b[b.gene=="CHST3"];a.scatter(f.young_median,f.older_median,c=R,s=23);a.axvline(0,c=G,lw=.4);a.axhline(0,c=G,lw=.4);a.set(xlabel="16 y (NP − OAF)",ylabel="59 y (NP − OAF)")
    d=table("Workbook MRI sensitivity").query("excluded_level=='none'").set_index("gene")[["marginal_rho","adjusted_partial_rank_r"]];m=d.copy();m.columns=["Site","Adjusted"]
    a=p.panel("c","Matrix proteins and MRI",m,"Site-level rank correlations and the archived adjusted rank coefficient for six proteins in the 59-year spine.");heat(a,m,limit=1,label="ρ")
    d=table("Human tissue coverage").dropna(subset=["difference"]).set_index("gene")
    a=p.panel("d","Clinical tissue proteome",d,"Severe-minus-mild contrasts among eligible proteins in the independent clinical proteome; whiskers give the archived 95% intervals.")
    a.errorbar(d.difference,d.index,xerr=[d.difference-d.ci_lo,d.ci_hi-d.difference],fmt="o",ms=3,c=B);a.axvline(0,c=G,ls=":");a.set_xlabel("Severe − mild")
    m=table("Workbook ACAN domain coverage").pivot_table(index="region",columns="donor",values="coverage_fraction");m=m.reindex(["G1","IGD","G2","KS","CS1","CS2","G3"]);m.columns=[{"aged":"59 y","young":"16 y"}.get(x,x) for x in m.columns]
    a=p.panel("e","Aggrecan domain recovery",m,"Mean sequence-coverage fraction by aggrecan domain and spine across the available central specimens. Coverage reflects detectable core peptides.");heat(a,m,limit=(0,1),cmap=SEQ,label="Fraction")
    p.finish()
