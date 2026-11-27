"""Rebuild the two primary epidemiology plates from the 2,070 archived endpoint rows."""
from population import D,age,country,select
from studio import *
from matplotlib.collections import PatchCollection
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch
from matplotlib.colors import Normalize, TwoSlopeNorm, ListedColormap
from matplotlib.ticker import MaxNLocator
import hashlib,re
GB=SRC/"Population panel values"
GB.mkdir(exist_ok=True)
SDI=["Low SDI","Low-middle SDI","Middle SDI","High-middle SDI","High SDI"]
def match_sources():
    verified=[]
    for raw,rows in D.groupby("source_file"):
        path=Path(raw); packed=SRC/"Endpoint workbooks"/path.parent.name/path.name
        if not packed.exists():
            import shutil
            packed.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(path,packed)
        rawhash=hashlib.sha256(packed.read_bytes()).hexdigest()
        assert set(rows.source_file_SHA256)=={rawhash}
        wb=pd.read_excel(packed)
        for row in rows.itertuples():
            record=wb.iloc[row.source_row_number-2]
            assert str(record[next(c for c in wb if c.lower()=="location")]).strip()==row.location
            if row.table_kind=="age":assert record["Age(years)"]==row.age_label
            for yr in [1990,2023]:
                for kind,prefix in [("thousands","n"),("per100000","r")]:
                    col=next(c for c in wb if str(yr) in c and kind in c)
                    vals=[float(v) for v in re.findall(r"[-+]?\d+(?:\.\d+)?",str(record[col]).replace(" ",""))]
                    target=[getattr(row,prefix+str(yr)+k) for k in ["","_lo","_hi"]]
                    assert np.allclose(vals,target,rtol=0,atol=1e-7),(row.location,yr,col,vals,target)
        verified.append((path.parent.name,path.name,rawhash,len(rows)))
    pd.DataFrame(verified,columns=["sex","workbook","sha256","rows"]).to_csv(GB/"Workbook verification.tsv",sep="\t",index=False)
@lru_cache(None)
def polygons():
    data=json.loads((SRC/'NaturalEarth10m_v5.1.2.geojson').read_text('utf8'))
    out=[]
    for ix,feat in enumerate(data["features"]):
        geom=feat["geometry"];polys=[geom["coordinates"]] if geom["type"]=="Polygon" else geom["coordinates"]
        for poly in polys:
            pts=[];codes=[]
            for ring in poly:
                v=np.asarray(ring,float)
                if len(v)<4:continue
                # Preserve the whole ring; PDF renderer handles line simplification.
                pts.extend(v);codes.extend([MPath.MOVETO]+[MPath.LINETO]*(len(v)-2)+[MPath.CLOSEPOLY])
            if pts:out.append((ix,PathPatch(MPath(pts,codes))))
    return out
def ageplot(a,change=False):
    for sex,c in [("Both",INK),("Female",R),("Male",B)]:
        s=age(sex);v=s.r_relative_change_pct if change else s.r2023/1000
        a.plot(s.index,v,c=c,ls="--" if sex=="Male" else "-",label=sex)
        if not change:a.fill_between(s.index.to_numpy(float),s.r2023_lo.to_numpy()/1000,s.r2023_hi.to_numpy()/1000,color=c,alpha=.095)
    a.set_xlabel("Age group start (years)");a.legend(loc="best",fontsize=6.0)
def atlas1():
    p=Atlas(1);v=country();d=country(metric="DALY")
    a=p.ax(0,0,8,"Where low back pain is most prevalent",v[["r2023","r2023_lo","r2023_hi"]],"Archived 2023 age-standardized prevalence per 100,000. Natural Earth provides polygons for 203 of 204 locations. Tokelau is included in all country summaries. Unmatched polygons are grey.")
    cmap=LinearSegmentedColormap.from_list("aspr",["#F3E5AE","#E4A147","#D66C47","#9C436E","#44336F"]);mapdata(a,v,"r2023",cmap,Normalize(4800,14500),"Age-standardized prevalence per 100,000")
    z=pd.DataFrame({"year":[2010,2023],"million":[58.6,70.4],"lower":[41.4,49.7],"upper":[78.9,95.1]})
    a=p.ax(0,8,12,"Global disability",z,"GBD 2023 Collaborators’ published global years lived with disability (YLDs), all ages, with marginal 95% uncertainty intervals.");a.errorbar([0,1],z.million,yerr=[z.million-z.lower,z.upper-z.million],fmt="o",ms=5,c=R,capsize=3);a.set_xticks([0,1],z.year);a.set(xlim=(-.65,1.65),ylabel="YLDs (millions)")
    a=p.ax(1,0,4,"Cases versus rate",v[["count_millions_2023","r2023"]],"National prevalent-case counts versus age-standardized rates. Every point represents one location.");a.scatter(v.count_millions_2023,v.r2023/1000,s=8,c=v.r2023,cmap=cmap,alpha=.8,lw=.15,edgecolors=G);a.set(xscale="log",xlabel="Prevalent cases (millions)",ylabel="Rate (10³ per 100,000)")
    reg=select("region","Prevalence","Both").query("geography_level=='GBD_region'").set_index("location");r=reg.count_millions_2023.sort_values()
    a=p.ax(1,4,8,"Largest regional caseloads",r,"Six largest of 21 GBD regions by prevalent-case count. All 21 are supplied.");rankline(a,r.tail(6),"Millions of cases")
    m=select("region","DALY","Both").set_index("location").loc[SDI];a=p.ax(1,8,12,"Disability across SDI",m[["r2023","r2023_lo","r2023_hi"]],"Age-standardized DALY rates across all five Socio-demographic Index strata with their original 95% uncertainty intervals.")
    a.errorbar(m.r2023,range(5),xerr=[m.r2023-m.r2023_lo,m.r2023_hi-m.r2023],fmt="o",c=B,ms=3);a.set_yticks(range(5),["Low","Low-mid","Mid","High-mid","High"]);a.set_xlabel("DALYs per 100,000")
    ages=pd.concat([age(s).assign(sex_group=s) for s in ["Both","Female","Male"]])
    a=p.ax(2,0,6,"Age and sex at prevailing rates",ages,"Global age-specific prevalence per 100,000 by sex; shading is the original 95% uncertainty interval.");ageplot(a);a.set_ylabel("Rate (10³ per 100,000)")
    m=pd.concat([age(s).n2023.rename(s)/1000 for s in ["Female","Male"]],axis=1)
    a=p.ax(2,6,12,"Age distribution of prevalent cases",m,"Global age-specific numbers of prevalent cases in millions, separated by sex.");a.stackplot(m.index,m.Male,m.Female,colors=[B,R],labels=["Male","Female"],alpha=.8);a.set(xlabel="Age group start (years)",ylabel="Cases (millions)");a.legend()
    r=country("Female").r2023/country("Male").r2023
    a=p.ax(3,0,4,"National sex gap",r,"Distribution of female-to-male age-standardized prevalence rate ratios across 204 locations.");a.hist(r,bins=15,color=P,edgecolor="white",lw=.4);a.axvline(1,c=G,ls=":");a.set(xlabel="Female / male rate",ylabel="Countries")
    n=v.n2023.sort_values(ascending=False);r=100*n.cumsum()/n.sum()
    a=p.ax(3,4,8,"Geographic concentration",r,"Cumulative share of the sum of national case counts, ranked from largest to smallest.");a.fill_between(np.arange(1,205),0,r.to_numpy(),color=C,alpha=.23);a.plot(range(1,205),r,c=C);a.plot([1,204],[0,100],":",c=G);a.set(xlabel="Countries, largest first",ylabel="Cumulative cases (%)")
    y=d.n2023/v.n2023
    a=p.ax(3,8,12,"Disability per prevalent case",y,"Ratio of national all-age DALYs to prevalent cases for each country. This is an aggregate burden ratio.");a.hist(y.dropna(),bins=14,color=Y,edgecolor="white",lw=.4);a.set(xlabel="DALYs / prevalent cases",ylabel="Countries");a.xaxis.set_major_locator(MaxNLocator(3))
    x=D.query("table_kind=='age' and metric=='Prevalence' and sex in ['Female','Male']").pivot_table(index="location",columns=["sex","age_start"],values="r2023");rr=(x.Female/x.Male).reindex(SDI);rr.index=["Low","Low-mid","Mid","High-mid","High"];rr.columns=[int(i) for i in rr]
    a=p.ax(4,0,8,"How the sex gap varies with age and development",rr,"Female-to-male age-specific prevalence rate ratios at 19 ages in five SDI strata.");heat(a,rr,limit=(1,2),cmap=SEQ,label="F/M");a.set_xticks(range(0,19,2),list(rr.columns[::2]),rotation=0);a.set_xlabel("Age group start (years)")
    z=select("region","Prevalence","Both").query("location=='Global'");d=D.query("location=='Global' and table_kind=='region' and metric=='Prevalence'").set_index("sex")
    a=p.ax(4,8,12,"Global case estimates",d[["count_millions_2023","count_millions_2023_lo","count_millions_2023_hi"]],"Direct all-age global prevalent-case estimates from the project workbooks with source 95% UIs. The global row is independently reported.");m=d.count_millions_2023;a.errorbar(m,d.index,xerr=[m-d.count_millions_2023_lo,d.count_millions_2023_hi-m],fmt="o",ms=3,c=C);a.set_xlabel("Prevalent cases (millions)");p.finish()
def atlas2():
    p=Atlas(2);v=country();d=country(metric="DALY");n=v.n_relative_change_pct;r=v.r_relative_change_pct
    a=p.ax(0,0,8,"Change in age-standardized prevalence",v[["r1990","r2023","r_relative_change_pct"]],"Endpoint percentage change in age-standardized prevalence for the 203 mapped locations. The diverging scale is centred at zero; all 204 estimates are supplied.")
    change=LinearSegmentedColormap.from_list("country_change",[(0,"#193B70"),(.30,"#24648C"),(.43,"#53A5AE"),(.48,"#B4D9D1"),(.5,"#FAF5E8"),(.52,"#F5D0AE"),(.6,"#DB9063"),(1,"#A03349")])
    mapdata(a,v,"r_relative_change_pct",change,TwoSlopeNorm(vmin=-30,vcenter=0,vmax=30),"1990 to 2023 change (%)")
    z=pd.DataFrame({"change":[20.1,-4.9],"lo":[18.6,-5.5],"hi":[21.7,-4.3]},index=["YLD count","Std. rate"])
    a=p.ax(0,8,12,"Published 2010–23 change",z,"GBD 2023 Collaborators’ global changes in YLD count and age-standardized YLD rate, with the published uncertainty intervals for change.");a.errorbar(z.change,z.index,xerr=[z.change-z.lo,z.hi-z.change],fmt="o",ms=4,c=R,capsize=3);a.axvline(0,c=G,ls=":");a.set_xlabel("Change (%)")
    a=p.ax(1,0,5,"Counts and rates can diverge",v[["n_relative_change_pct","r_relative_change_pct"]],"All countries, comparing the percentage changes in prevalent-case number and standardized prevalence. Symmetric logarithmic count axis outside ±25%.");a.scatter(n,r,c=np.where((n>0)&(r<0),C,"#A5A8AF"),s=8,lw=0,alpha=.75);a.set_xscale("symlog",linthresh=25);a.axvline(0,c=G,ls=":");a.axhline(0,c=G,ls=":");a.set(xlabel="Case-count change (%)",ylabel="Std. rate change (%)")
    r=select("region","Prevalence","Both").query("geography_level=='GBD_region'").set_index("location").count_absolute_delta_millions.sort_values()
    a=p.ax(1,5,9,"Regional additions",r,"Five regions with the largest absolute case increases from 1990 to 2023. All 21 are supplied.");rankline(a,r.tail(5),"Additional cases (millions)")
    z=v.n2023.rank(ascending=False)-v.n1990.rank(ascending=False)
    a=p.ax(1,9,12,"Changes in case rank",z,"Change in national prevalence-count rank among 204 locations. Negative differences indicate movement toward rank 1.");a.hist(z,bins=16,color=B,edgecolor="white",lw=.3);a.axvline(0,c=G,ls=":");a.set(xlabel="Rank difference",ylabel="Countries")
    aa=age("Both");dx=aa.n2023-aa.n1990;pc=dx/dx.sum()*100
    a=p.ax(2,0,6,"Ages contributing the global increase",pc,"Each age group’s contribution to the change in the sum of global age-specific prevalent-case counts.");a.bar(pc.index,pc,width=3.8,color=np.where(pc>=0,C,R));a.set(xlabel="Age group start (years)",ylabel="Share of net increase (%)")
    ages=pd.concat([age(s).assign(sex_group=s) for s in ["Both","Female","Male"]]);a=p.ax(2,6,12,"Age-specific rate changes",ages,"Endpoint percentage change in global age-specific prevalence for females, males and both sexes.");ageplot(a,True);a.axhline(0,c=G,lw=.45);a.set_ylabel("Rate change (%)")
    rg=select("region","DALY","Both").set_index("location").reindex(SDI)
    a=p.ax(3,0,4,"DALY growth across SDI",rg[["n_relative_change_pct","r_relative_change_pct"]],"Count and age-standardized DALY rate changes in each SDI stratum.");a.plot(range(5),rg.n_relative_change_pct,"o-",ms=3,color=C,label="Count");a.plot(range(5),rg.r_relative_change_pct,"s--",ms=3,color=R,label="Rate");a.set_xticks(range(5),["L","LM","M","HM","H"]);a.set_ylabel("Change (%)");a.legend()
    m=pd.concat([country(s).r_relative_change_pct.rename(s) for s in ["Male","Female"]],axis=1)
    a=p.ax(3,4,8,"Sex-specific country changes",m,"Percentage changes in male and female standardized prevalence in each location. The diagonal denotes equal changes.");a.scatter(m.Male,m.Female,s=7,c=P,lw=0,alpha=.7);lo,hi=np.nanmin(m),np.nanmax(m);a.plot([lo,hi],[lo,hi],":",c=G);a.set(xlabel="Male change (%)",ylabel="Female change (%)")
    parts=pd.Series([207.818854,113.767633,-74.284302],index=["Growth","Ageing","Rates"])
    a=p.ax(3,8,12,"Global demographic drivers",parts,"Published global decomposition of the change in prevalent cases, from Alotaibi et al., Table 4. Each contribution is in millions.");a.bar(parts.index,parts,color=[C,B,R],width=.65);a.axhline(0,c=G,lw=.5);a.set_ylabel("Cases (millions)")
    m=select("age","DALY","Both");m=m[m.location.isin(SDI)].pivot(index="location",columns="age_start",values="r_relative_change_pct").reindex(SDI);m.index=["Low","Low-mid","Mid","High-mid","High"]
    a=p.ax(4,0,7,"Disability-rate changes across age and SDI",m,"Age-specific DALY rate changes (%) across the five development strata. Full numerical differences are available for each age.");heat(a,m,limit=max(abs(m.min().min()),abs(m.max().max())),label="%");a.set_xticks(range(0,19,2),[int(k) for k in m.columns[::2]],rotation=0);a.set_xlabel("Age group start (years)")
    a1=age("Female");a2=age("Male");m=pd.DataFrame({y:100*a1[f"n{y}"]/(a1[f"n{y}"]+a2[f"n{y}"]) for y in [1990,2023]})
    a=p.ax(4,7,12,"Female share of cases by age",m,"Female percentage of female-plus-male prevalent cases in each global age band, shown for the two observed endpoints.");a.plot(m.index,m[1990],".--",ms=2,c=G,label="1990");a.plot(m.index,m[2023],".-",ms=2,c=R,label="2023");a.set(xlabel="Age group start (years)",ylabel="Female cases (%)");a.legend();p.finish()
if __name__=="__main__":
    from burden import run
    match_sources();run(1);run(2)

