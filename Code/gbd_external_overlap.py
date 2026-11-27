"""Compare the endpoint workbooks to published GBD 2023 tables on their shared scope."""
from pathlib import Path
import hashlib
import io
import re
from zipfile import ZipFile
import numpy as np
import pandas as pd
import pymupdf

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "Source"
EDITION = SOURCE / "Edition"
CACHE = ROOT / "Proof" / "GBD source comparison"
ASEAN_URL = "https://mdpi-res.com/d_attachment/jcm/jcm-15-07476/article_deploy/jcm-15-07476-s001.zip"
CHINA_URL = "https://www.tobaccoinduceddiseases.org/SuppFile/219036/12651/6aa4d50f3c02c3aae3438591eb3270b5/"
ASEAN_DOI = "10.3390/jcm15197476"
CHINA_DOI = "10.18332/tid/219036"
COUNTRIES = ["Brunei", "Cambodia", "Indonesia", "Laos", "Malaysia", "Myanmar", "Philippines", "Singapore", "Thailand", "Vietnam"]
LOCATIONS = {"Brunei":"Brunei Darussalam", "Laos":"Lao People's Democratic Republic", "Vietnam":"Socialist Republic of Viet Nam"}
NUMBER = r"[0-9]+(?:,[0-9]{3})*(?:\.[0-9]+)?"
INTERVAL = re.compile(rf"({NUMBER})\s*\(\s*({NUMBER})\s*[–−-]\s*({NUMBER})\s*\)")

def document(name, url):
    path = CACHE / name
    if path.is_file():
        return path
    import requests
    response = requests.get(url, timeout=(15, 60))
    response.raise_for_status()
    data = response.content
    if url.endswith(".zip"):
        with ZipFile(io.BytesIO(data)) as archive:
            pdfs = [f for f in archive.namelist() if f.lower().endswith(".pdf")]
            if len(pdfs) != 1:
                raise ValueError("Expected one publisher supplement PDF.")
            data = archive.read(pdfs[0])
    if not data.startswith(b"%PDF-"):
        raise ValueError("Publisher did not return a PDF.")
    path.write_bytes(data)
    return path

def country_rows(page_text, locations, end_marker):
    body = " ".join(page_text.split()).split(end_marker, 1)[0]
    p = len(body)
    result = {}
    for loc in reversed(locations):
        i = body.rindex(loc + " ", 0, p)
        result[loc] = body[i+len(loc):p]
        p = i
    return result

def printed_half_unit(value):
    return .5 * 10 ** (-len(value.partition(".")[2]))

def compare_sdi(local):
    from lxml import etree
    doi = "10.2147/JPR.S651675"
    url = "https://pmc-oa-opendata.s3.amazonaws.com/PMC13678426.1/PMC13678426.1.xml"
    path = CACHE / "SDI full text.xml"
    if not path.is_file():
        import requests
        result = requests.get(url, timeout=(15,45))
        result.raise_for_status()
        data = result.content
    else:
        data = path.read_bytes()
    root = etree.fromstring(data)
    if doi not in root.xpath("//article-id[@pub-id-type='doi']/text()"):
        raise ValueError("Unexpected article for the SDI comparison.")
    if not path.exists():
        path.write_bytes(data)
    obs = []
    config = {"Table 1":[("2023","Both","Rate")], "Table 2":[("2023","Both","Count")], "Table 3":[("Female","Female","Rate"),("Male","Male","Rate")]}
    for table in root.xpath("//table-wrap"):
        name = table.findtext("label")
        if name not in config:
            continue
        header,subhead = table.xpath(".//thead/tr")
        labels = []
        for cell in header.xpath("th|td"):
            labels.extend(["".join(cell.itertext()).strip()] * int(cell.get("colspan","1")))
        lower = ["".join(c.itertext()).strip() for c in subhead.xpath("th|td")]
        headers = list(zip(labels,lower))
        for row in table.xpath(".//tbody/tr"):
            cells = ["".join(c.itertext()).strip() for c in row.xpath("td|th")]
            loc = cells[0]
            for head,sex,metric in config[name]:
                field = ("Prevalence",head)
                assert headers.count(field)==1
                raw = cells[headers.index(field)]
                ref = float(raw.replace(",",""))
                number = metric=="Count"
                v = local.loc[("region",loc,sex,"Prevalence"), "n2023" if number else "r2023"] / (1000 if number else 1)
                tolerance = printed_half_unit(raw) + (.005 / 1000 if number else .005)
                obs.append(dict(doi=doi, published_table=name, year=2023, location=loc, sex=sex, measure="Prevalence", endpoint=metric, units="millions of persons" if number else "per 100,000 (age-standardized)",published=ref,workbook=v,difference=v-ref,rounding_allowance=tolerance,compatible_at_printed_precision=abs(v-ref)<=tolerance+1e-8))
    d=pd.DataFrame(obs)
    assert len(d)==20 and d.location.nunique()==5 and not d.duplicated(["location","sex","endpoint"]).any()
    for _,group in d.groupby(["endpoint","sex"]):
        assert group.sort_values("published").location.tolist()==group.sort_values("workbook").location.tolist()
    d.to_csv(EDITION/"Published GBD SDI overlap.tsv", sep="\t",index=False,float_format="%.10g")
    print("SDI comparisons by stratum", d.groupby("location").compatible_at_printed_precision.agg(["sum","size"]).to_dict("index"))

def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    a = document("ASEAN primary supplement.pdf", ASEAN_URL)
    c = document("China supplement.pdf", CHINA_URL)
    local = pd.read_csv(SOURCE / "Population endpoints.tsv", sep="\t")
    local = local[local.table_kind.isin(["country","region"])].set_index(["table_kind","location","sex","metric"])
    assert local.index.is_unique
    results = []
    def add(doi, table, loc, sex, metric, kind, year, interval):
        location = LOCATIONS.get(loc,loc)
        item = local.loc[("region" if loc=="Global" else "country",location,sex,metric)]
        prefix = ("n" if kind=="Count" else "r") + str(year)
        scale = 1000.0 if kind=="Count" else 1.0
        row = dict(doi=doi, published_table=table, location=location, sex=sex,
                   measure=metric, endpoint=kind, year=year,
                   units=("persons" if metric=="Prevalence" else "DALYs") if kind=="Count" else "per 100,000 (age-standardized)")
        for name,suffix,printed in zip(["point","lower","upper"],["","_lo","_hi"],interval):
            ref = float(printed.replace(",",""))
            observed = float(item[prefix+suffix])*scale
            tol = scale*.005+printed_half_unit(printed)
            gap = observed-ref
            row.update({f"published_{name}":ref,f"workbook_{name}":observed,f"difference_{name}":gap,f"rounding_allowance_{name}":tol,f"compatible_at_printed_precision_{name}":abs(gap)<=tol+1e-6})
        assert row["published_lower"]<=row["published_point"]<=row["published_upper"]
        assert row["workbook_lower"]<=row["workbook_point"]<=row["workbook_upper"]
        results.append(row)
    with pymupdf.open(a) as doc:
        s1=doc[1].get_text()
        s22=doc[3].get_text()
        assert "Table S1." in s1 and "Table S2.2." in s22 and "low back pain" in s22.lower()
        for loc,text in country_rows(s22,["Global",*COUNTRIES],"Data in parentheses").items():
            vals = INTERVAL.findall(text)
            assert len(vals)==8,(loc,len(vals))
            for metric,obs in [("Prevalence",vals[:4]),("DALY",vals[4:])]:
                for (kind,year),q in zip([("Count",1990),("Count",2023),("Rate",1990),("Rate",2023)],obs):
                    add(ASEAN_DOI,"S2.2",loc,"Both",metric,kind,year,q)
        for loc,text in country_rows(s1,COUNTRIES,"Data in parentheses").items():
            female,male=text.split("Male",1)
            for sex,section in [("Female",female),("Male",male)]:
                values=INTERVAL.findall(section);assert len(values)==5
                add(ASEAN_DOI,"S1",loc,sex,"Prevalence","Rate",2023,values[1])
    with pymupdf.open(c) as doc:
        compact="".join(doc[0].get_text().split())
        assert "all-agepopulation" in compact and "secondaryanalysisofGBD2023estimates" in compact
        raw=compact.split("ChinaPrevalence",1)[1].split("YLDs",1)[0]
        vals=INTERVAL.findall(raw)
        assert len(vals)==4
        for (kind,year),q in zip([("Count",1990),("Rate",1990),("Count",2023),("Rate",2023)],vals):
            add(CHINA_DOI,"S1","China","Both","Prevalence",kind,year,q)
    out=pd.DataFrame(results).sort_values(["doi","published_table","location","sex","measure","endpoint","year"])
    assert len(out)==112 and not out.duplicated(["doi","location","sex","measure","endpoint","year"]).any()
    both=out.query("sex=='Both' and location!='Global'").pivot(index=['doi','location','measure','endpoint'],columns='year',values=['published_point','workbook_point'])
    change=pd.DataFrame({k:both[k][2023]-both[k][1990] for k in ('published_point','workbook_point')})
    change['same_direction']=np.sign(change.published_point)==np.sign(change.workbook_point)
    age=pd.read_csv(SOURCE/'Age and turnover/Verified global age components.tsv',sep='\t').query("sex=='Both'")
    gl=out.query("location=='Global' and measure=='Prevalence' and endpoint=='Count'").set_index('year')
    for year in (1990,2023):
        assert abs(age['cases'+str(year)].sum()-gl.loc[year,'published_point'])<=.006
    out.to_csv(EDITION/'Published GBD endpoint overlap.tsv',sep='\t',index=False,float_format='%.10g')
    compare_sdi(local)
    print('References',[(p.name,hashlib.sha256(p.read_bytes()).hexdigest()[:16]) for p in (a,c)])
    print('Country point comparisons',len(out.query("location!='Global'")))
    print(out.query("location!='Global'").groupby(['measure','endpoint']).compatible_at_printed_precision_point.agg(['sum','count']).to_string())
    print('Matched trend directions',change.same_direction.sum(),len(change))
    print('Global comparison',gl.published_point.to_dict())
if __name__=='__main__':
    run()

