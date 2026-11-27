from studio import *
Band = Extra
def lines(a,d,cols,colors,ylabel):
    for k,c in zip(cols,colors):a.plot(np.arange(len(d)),d[k],".-",color=c,label=k)
    a.set_xticks(range(len(d)),d.index,rotation=45,ha="right");a.set_ylabel(ylabel);a.legend()
def tissue():
    p=Band(6,5,["aabc","deff","gghh"],115)
    d=table("Gurr regional amounts"); wide=d.pivot(index="level",columns="region",values="total_nmol_mg_dry").reindex(d.level.unique())
    a=p.panel("a","Regional disaccharide pool",wide,"Total disaccharides per unit dry tissue across nine levels of one spine, using the denominator in Gurr Table 4.");lines(a,wide,["NP","AF"],[C,R],"nmol / mg dry tissue")
    delta=table("Gurr matched levels").set_index("level")
    x=delta.cs6_nmol_mg_NP_over_AF;y=delta.cs6_mol_pct_NP_over_AF
    a=p.panel("b","Amount versus mole fraction",delta,"Each point is one level with paired regional data. Axes compare central-to-annular enrichment of mono-6S amount and of its molar share.")
    a.scatter(x,y,c=B,s=18);a.axvline(1,c=G,ls=":");a.axhline(1,c=G,ls=":");a.set(xlabel="6S amount, NP/AF",ylabel="6S mol%, NP/AF")
    m=table("Human disc disaccharide composition").query("species=='Di-0S'").pivot(index="region",columns="age_stratum",values="reported_percent")
    a=p.panel("c","Unsulfated chondroitin",m,"Reported unsulfated disaccharide fraction across three regions in the two pooled human age strata of Martins et al.");heat(a,m,limit=(0,m.max().max()),cmap=SEQ,label="mol %")
    m=table("Human disc disaccharide composition").query("species=='Di-4S'").pivot(index="region",columns="age_stratum",values="reported_percent")
    a=p.panel("d","Annular 4S asymmetry",m,"Anterior, posterior and central 4S fractions in the Martins tissue pools. Lines identify the age strata.")
    for n,c in zip(m.columns,[C,R]):a.plot(range(3),m[n].reindex(["Anterior AF","NP","Posterior AF"]),".-",c=c,label=n)
    a.set_xticks(range(3),["Ant. AF","NP","Post. AF"],rotation=22,ha="right");a.set_ylabel("4S (mol %)");a.legend()
    d=table("Family positional ratios").query("assay=='Urine product'").set_index("member")
    a=p.panel("e","Urinary 6S:4S",d,"Urinary disaccharide ratios in the CHST3-deficient family (van Roij et al.). Urine is a systemic specimen.");dots(a,d.ratio_6_to_4,"6S / 4S",B)
    m=table("Fibroblast CS chemistry").pivot(index="sample",columns="composition_bin",values="published_percent")
    a=p.panel("f","Fibroblast product spectrum",m,"Published within-sample disaccharide fractions in fibroblasts of the p.Arg304Gln study. Grey denotes unavailable percentages.");heat(a,m,limit=(0,100),cmap=SEQ,label="Reported %")
    m=table("Gurr matched levels").set_index("level");m=m[["total_nmol_mg_dry_NP_over_AF","cs6_cs4_NP_over_AF"]].dropna()
    a=p.panel("g","Pool size and positional bias",m,"Total disaccharide enrichment compared with the 6S:4S ratio contrast at the seven levels with both quantities. Points represent levels of one spine.")
    a.scatter(m.iloc[:,0],m.iloc[:,1],c=C);a.axhline(1,c=G,ls=":");a.axvline(1,c=G,ls=":");a.set(xlabel="Total pool, NP/AF",ylabel="(6S:4S) NP/AF")
    d=table("Koike product comparisons").query("system=='Human HeLa'").set_index("condition")
    m=d[["total_CS_pct_change_vs_mock","ratio_of_mean_amounts_pct_change_vs_mock"]].dropna();m.columns=["Total CS","6S:4S"]
    a=p.panel("h","Changing the kinase context",m,"FAM20C knockdown, overexpression and mutant constructs in human HeLa cells. Comparison with mock uses mean amounts for the 6S:4S ratio. This cell system is independent of disc chemistry.")
    for k,v in m.iterrows():a.plot([0,1],v.to_numpy(),".-",c=R if 'KD' in k else C,alpha=.72)
    a.set_xticks([0,1],m.columns);a.axhline(0,c=G,ls=":");a.set_ylabel("Difference from mock (%)")
    p.finish()
def enzyme():
    p=Band(7,7,["aabc","ddee"],89)
    d=table("CHO full matrix");pick=["WT","Xylt2","B3galt6","B3gat3","Chsy1","Chpf","Ext1","Ext2","Chst11/12/13","Chst3 KI"]
    m=d[(d.genotype.isin(pick))&(d.analyte=="Total")].pivot(index="genotype",columns="gag_class",values="value").reindex(pick)
    a=p.panel("a","Allocation to CS/DS and HS",m,"Class-total pmol in ten biochemically selected CHO genotypes. Colour shows log₁₀(1 + measured pmol). Grey preserves the source’s unquantified entries.");q=np.log10(1+m);heat(a,q.T,limit=(0,q.max().max()),cmap=SEQ,label="log₁₀(1+pmol)")
    h=table("H7 acceptor means");m=h.pivot(index="group",columns="readout",values="WT_relative_mean_pct");m.index=m.index.str.replace("H7-","");m.columns=[{"endogenous_GAG":"GAG","cell_lysate_B3GALT6_activity":"Enzyme","4MUX_nominal_lower":"Low Xyl","4MUX_nominal_higher":"High Xyl","cotransfected_decorin_His":"Decorin"}[v] for v in m.columns]
    a=p.panel("b","B3GALT6 complementation",m,"Five readouts for six H7 constructs, scaled to the wild-type mean for each assay. The colour saturates at 150%; full percentages are supplied.");heat(a,m,limit=(0,150),cmap=SEQ,label="% WT")
    m=table("H7 denominator verification");m=m[m.group=="H7-GlcAT-I"].set_index("readout");abbr=["Enzyme" if "lysate" in x else "GAG" if "endogenous" in x else "Low" if "lower" in x else "High" if "higher" in x else "Decorin" for x in m.index];m.index=abbr
    a=p.panel("c","GlcAT-I bypass",m,"GlcAT-I recovery expressed as percentage of the WT-minus-mock increment, calculated independently for each endpoint.");dots(a,m.WT_increment_percent,"WT increment (%)",R)
    f=table("Acceptor fits").pivot(index="enzyme",columns="state",values="apparent_Km_uM")
    a=p.panel("d","Acceptor concentration dependence",f,"Apparent Km by enzyme and acceptor state from the archived positive-parameter fits. Values above the experimental range are extrapolations; measured curves are shown above.")
    for k,v in f.iterrows():a.plot(range(len(v)),v,"o-",ms=3,label=k)
    a.set_yscale("log");a.set_xticks(range(len(f.columns)),[s.replace("unphosphorylated","Unphos.").replace("phosphorylated","Phos.").replace("non-Phos.","Non-phos.") for s in f.columns]);a.set_ylabel("Apparent Km (µM)");a.legend()
    d=table("CHO full matrix");sel=d[(d.gag_class=="CS_DS")&d.analyte.isin(["D0a0","D0a4","D0a6"])].pivot(index="genotype",columns="analyte",values="value")
    m=sel.reindex(["WT","Chst11","Chst12","Chst14","Chst11/12/13","Chst3 KI"]);m.columns=[{"D0a0":"0S","D0a4":"4S","D0a6":"6S"}[x] for x in m.columns]
    a=p.panel("e","Other positional enzymes",m,"Measured unsulfated, mono-4S and mono-6S products across 4-O-sulfotransferase knockouts and the Chst3 knock-in (CHO). Unquantified cells remain grey.");q=np.log10(1+m);heat(a,q.T,limit=(0,q.max().max()),cmap=SEQ,label="log₁₀(1+pmol)")
    p.finish()
