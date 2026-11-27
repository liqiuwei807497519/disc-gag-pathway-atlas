from studio import *
Band = Extra
def pressure():
    p=Band(8,4,["aabc","ddef","gghh"],118)
    d=table("Rat components").query("eligible==True"); mm=d.pivot_table(index=["gene","primary_step"],columns="group",values="log2_median_centered_gene_mean");mm["delta"]=mm.Pressure-mm.Control
    def steps(key,prefix,title,lg):
        xx=mm.reset_index();xx=xx[xx.primary_step.str.startswith(prefix)].set_index("gene");a=p.panel(key,title,xx,lg);v=xx.delta.sort_values()
        if len(v)>8:
            a.bar(range(len(v)),v,color=np.where(v>=0,R,C),width=.75)
            ticks=[0,len(v)//2,len(v)-1];a.set_xticks(ticks,v.index[ticks],rotation=20,ha="right");a.set_ylabel("Load − control (log2)")
        else:
            a.barh(v.index,v,color=np.where(v>=0,R,C));a.set_xlabel("Load − control (log2)")
        a.tick_params(axis="y",labelsize=6.0)
    steps("a","DISPLAY_substrate","Precursor supply","Group-mean contrasts for measured precursor-supply proteins, including UDP-sugar and PAPS metabolism.")
    steps("b","DISPLAY_Golgi","Golgi donor transport","Measured Golgi nucleotide-sugar and sulfate-donor transport proteins, under the same six-preparation design.")
    x=mm.reset_index();z=x[x.primary_step.str.fullmatch("P[1-9]")];groups={f"P{i}":v.delta for i in range(1,10) if len(v:=z[z.primary_step==f"P{i}"])}
    a=p.panel("c","ER protein handling",z,"Measured protein effects by ER processing step, in pathway order from chaperones to ER-associated degradation. Points represent proteins, not loading replicates.");strip(a,groups,"Protein log2 change")
    x=mm.reset_index();v=x[x.primary_step=="DISPLAY_structural_ECM_comparator"].set_index("gene").delta.sort_values();a=p.panel("d","Collagen and structural matrix",v,"Complete measured structural ECM comparator set. Signed effects are group-mean differences.");dots(a,v,"Load − control (log2)",B,50)
    en=table("Rat enrichment");m=en[en.name.isin(["ECM proteoglycans","CS-GAG biosynthesis","Collagen formation","Extracellular matrix organization","Degradation of the extracellular matrix"])].set_index("name")
    a=p.panel("e","Matrix pathway directions",m,"Five named Reactome pathways from the complete 683-pathway analysis. Colour indicates direction. NES values are descriptive and adjusted P values are supplied with the panel data.")
    lab=["CS synthesis" if i=="CS-GAG biosynthesis" else "Matrix breakdown" if i.startswith("Degradation") else "Matrix organization" if i.startswith("Extracellular") else i for i in m.index];a.scatter(m.NES,lab,c=np.where(m.NES>=0,R,C),s=16);a.axvline(0,c=G,ls=":");a.set_xlabel("NES")
    d=table("Rat peptide effects");group={k:g.fixed_offset_median_difference for k,g in d.groupby("gene")}
    a=p.panel("f","Peptide-level response",d,"Distinct I/L-collapsed peptide groups for seven prespecified proteins. Medians are shown for peptide contrasts within the single exposure event.");strip(a,group,"Peptide log2 change")
    y=table("Paired gel cultures");m=y.pivot(index="gene",columns="donor",values="paired_log2_Gel_minus_TCPS")
    a=p.panel("g","Human NP matrix culture",m,"Paired gel-minus-plastic RNA in three human donors (24F, 53F and 55M encode age and sex). This material-context experiment has a different exposure from rat pressure.");heat(a,m,limit=5,label="log2 contrast")
    x=mm.reset_index();v=x[x.primary_step=="DISPLAY_proteoglycan_core_entities"].set_index("gene").delta.sort_values();a=p.panel("h","Proteoglycan core proteins",v,"All measured core-protein comparators in the rat panel, retaining positive and negative changes. Each protein contributes one effect.");dots(a,v,"Load − control (log2)",C)
    p.finish()
def ecology():
    p=Band(9,1,["aabc","ddee","ffgh","iijj"],156)
    g=table("GAG partner map");g=g.drop_duplicates(["ligand","gene"]);keys={"Chondroitin Sulfate A":"CS-A","Dermatan Sulfate":"DS","Heparan sulfate":"HS","Heparin":"Hep.","Hyaluronan":"HA"};g=g.assign(short=g.ligand.map(keys));assert g.short.notna().all()
    sets={k:set(v.gene) for k,v in g.groupby("short")};m=pd.DataFrame({u:{v:len(s&t)/len(s|t) for v,t in sets.items()}for u,s in sets.items()})
    a=p.panel("a","Overlap in recorded ligand partners",m,"Jaccard overlap of experimentally recorded protein partners for five MatrixDB ligand classes among proteins detected in human NP. Database coverage affects the values.");heat(a,m,limit=(0,1),cmap=SEQ,label="Jaccard")
    d=g[g.short=="HA"].set_index("gene")[["young_NP_minus_OAF","older_NP_minus_OAF"]].dropna(how="all");d.columns=["16 y","59 y"]
    a=p.panel("b","Hyaluronan partners",d,"Anatomical gradients of proteins with experimental hyaluronan associations in the retained MatrixDB records.");heat(a,d,limit=4,label="NP − OAF")
    direct=g.groupby(["short","interaction_type"]).size().unstack(fill_value=0);a=p.panel("c","Direct-binding records",direct,"Number of distinct ligand–protein pairs by archived experimental evidence type. Heparin and heparan sulfate are counted separately.")
    a.bar(direct.index,direct.get("direct interaction"),color=C);a.set_ylabel("Direct pairs")
    lf=table("Workbook Human spatial LFQ").groupby("gene").median(numeric_only=True);site=table("Workbook Human anatomical samples").set_index("run");genes=["HYAL1","ARSB","GALNS","GUSB","HEXA","HEXB","SGSH"]
    raw=lf.loc[genes,site.index].T.join(site[["zone","donor","level","MRI"]]);q=raw.groupby("zone")[genes].median().T.reindex(columns=["OAF","IAF","NP/IAF","NP"])
    a=p.panel("d","Enzymes of glycan turnover",q,"Compartment medians for detected glycan catabolic enzymes. The profile plot shows the three enzymes measured in all four compartments; the full seven-protein matrix is supplied.")
    for (gene,vals),color in zip(q.dropna().iterrows(),[C,R,B]):
        a.plot(range(4),vals,"o-",ms=3,color=color,label=gene)
    a.set_xticks(range(4),q.columns);a.set_ylabel("Median log2 LFQ");a.legend(ncols=3,fontsize=5.8)
    raw["CHST3"]=lf.loc["CHST3",site.index];cols=["CHST3"]+genes
    out=[]
    for donor,v in raw.groupby("donor"):
        # Remove compartment medians within each spine before rank comparison.
        res=v[cols]-v.groupby("zone")[cols].transform("median")
        for gene in genes:
            pair=res[["CHST3",gene]].dropna();val=pair.iloc[:,0].corr(pair.iloc[:,1],method="spearman") if len(pair)>=5 else np.nan
            out.append((donor,gene,len(pair),val))
    t=pd.DataFrame(out,columns=["spine","gene","paired_sites","rho"]);m=t.pivot(index="gene",columns="spine",values="rho");m.columns=["59 y" if x=="aged" else "16 y" for x in m.columns]
    a=p.panel("e","Within-compartment covariation",t,"CHST3–enzyme rank correlations after spine-specific compartment centring. Five paired sites were required. Point size reflects the number of eligible sites; shapes distinguish spines.")
    shown=t.dropna(subset=["rho"]); names=sorted(shown.gene.unique())
    for name,col,mk,off in [("young",C,"o",-.09),("aged",R,"s",.09)]:
        sub=shown[shown.spine==name];a.scatter(sub.rho,[names.index(v)+off for v in sub.gene],s=2+sub.paired_sites*1.2,alpha=.8,c=col,marker=mk,label="16 y" if name=="young" else "59 y")
    a.set_yticks(range(len(names)),names);a.set_xlim(-.5,.55);a.axvline(0,c=G,lw=.6,ls=":");a.set_xlabel("Within-compartment site ρ");a.legend(loc="lower right",fontsize=6)
    spec=pd.DataFrame({"substrate":["HA","CS-A","CS-C","Chn"]*2,"enzyme":["HYAL1"]*4+["SPAM1"]*4,"Km":[.40,.21,.64,1.20,.20,.13,.48,1.02],"Vmax":[23,30.5,10.8,9,.92,.94,.28,1.55],"efficiency":[57.5,145,16.9,7.5,4.5,7.5,.6,1.5]})
    a=p.panel("f","Hydrolysis of positional substrates",spec,"Apparent Vmax/Km for purified recombinant HYAL1 and SPAM1 at pH 4.0, Honda et al., Tables 1–2. The values are the authors’ reported coefficients.")
    for enz,ds in spec.groupby("enzyme"):a.plot(range(4),ds.efficiency,"o-",ms=3,label=enz)
    a.set_xticks(range(4),["HA","CS-A","CS-C","Chn"]);a.set_yscale("log");a.set_ylabel("Vmax / Km (published units)");a.legend()
    ph=pd.Series([1,.7,.2,2],index=["HA","CS-A","CS-C","Chn"])
    a=p.panel("g","SPAM1 at pH 5.5",ph,"Relative degradation rates measured with HA as the reference (Honda et al., Results). Chn denotes unsulfated chondroitin.");dots(a,ph,"Rate / HA",R,30)
    x=raw[raw.donor=="aged"];counts=x.loc[x.MRI.notna(),genes].count()
    m=x[genes].corrwith(x.MRI,method="spearman").where(counts>=5).dropna().sort_values()
    reported=pd.concat([m.rename("rho"),counts.rename("paired_sites")],axis=1)
    a=p.panel("h","Hydrolases and MRI",reported,"Pairwise-complete, descriptive site-level rank correlations between enzyme LFQ and MRI in the older spine. Five complete sites were required per estimate.");dots(a,m,"Site ρ",B,45)
    pairs=table("Workbook Paired anatomical contrasts");core=["HAPLN1","DCN","LUM","BGN","ACAN","VCAN"];m=pairs[pairs.gene.isin(core)].pivot_table(index="gene",columns=["donor","level"],values="NP_minus_OAF")
    m.columns=[("Y" if d=="young" else "O")+str(l) for d,l in m.columns]
    a=p.panel("i","Matrix carriers and link protein",m,"Level-specific central versus outer-AF gradients in proteoglycan core proteins and HAPLN1. Y and O denote the 16- and 59-year spines.");heat(a,m,limit=4,label="log2 contrast")
    # Use the native position of both type-I collagen chains and their relative shift against HYAL1.
    ref=lf.loc[["COL1A1","COL1A2"],site.index].median(axis=0)
    v=(lf.loc["HYAL1",site.index]-ref).rename("relative").to_frame().join(site[["zone","donor","level"]]);m=v.pivot_table(index="zone",columns="donor",values="relative",aggfunc="median").reindex(["OAF","IAF","NP/IAF","NP"])
    a=p.panel("j","Hydrolase relative to type I collagen",v,"HYAL1 log2 LFQ relative to the within-site median for the available COL1A1/COL1A2 chains, summarized by anatomical compartment. Differences between proteins are relative LFQ indices, not molecule ratios.")
    for s,c in [("young",C),("aged",R)]:a.plot(range(4),m[s],"o-",ms=3,c=c,label="16 y" if s=="young" else "59 y")
    a.set_xticks(range(4),m.index);a.set_ylabel("Relative log2 LFQ");a.legend()
    p.finish()
