from studio import *
D = pd.read_csv(SRC/"Population endpoints.tsv",sep="\t")
assert len(D)==2070 and not D.duplicated(["location","sex","metric","table_kind","age_label"]).any()
def select(kind,metric,sex):
    return D[(D.table_kind==kind)&(D.metric==metric)&(D.sex==sex)].copy()
def age(sex,metric="Prevalence"):
    return select("age",metric,sex).query("location=='Global'").sort_values("age_start").set_index("age_start")
def country(sex="Both",metric="Prevalence"):
    d=D[(D.geography_level=="country")&(D.sex==sex)&(D.metric==metric)]
    if len(d)!=204:d=select("country",metric,sex)
    assert len(d)==204
    return d.set_index("location")
