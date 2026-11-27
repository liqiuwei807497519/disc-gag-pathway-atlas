from atlas_forms import *

def four_sulphate(p):
    d=t('Gurr regional amounts');f=panel(p,'c',d,'4S amount per mg dry tissue versus the size of the total disaccharide pool in each available region of one spine. The sloping guides give constant 4S molar fractions. L2/3 is highlighted in each compartment. The derived amounts equal the measured pool multiplied by the reported molar fraction.')
    a=layer(f,[.20,.25,.75,.61])
    for frac in [.05,.10]:
        x=np.array([100,1000]);a.plot(x,x*frac,c=G,lw=.7,ls='--');a.text(915,915*frac,f'{100*frac:.0f}%',ha='right',va='bottom',fontsize=5.6,color=G)
    for nm,co,mk in [('AF',BLUE,'s'),('NP',TEAL,'o')]:
        sub=d[d.region.eq(nm)].dropna(subset=['total_nmol_mg_dry','cs4_nmol_mg'])
        a.scatter(sub.total_nmol_mg_dry,sub.cs4_nmol_mg,s=16,c=co,marker=mk,ec='white',lw=.35)
        rr=sub[sub.level=='L2/3'].iloc[0];a.scatter(rr.total_nmol_mg_dry,rr.cs4_nmol_mg,s=31,fc=co,marker=mk,ec=RED,lw=1.1)
    a.set(xlim=(80,1050),ylim=(0,110),xlabel='Total disaccharides (nmol/mg dry)',ylabel='4S (nmol/mg dry)');txt(f,.20,.89,'■ AF',color=BLUE);txt(f,.38,.89,'● NP',color=TEAL);txt(f,.61,.89,'Outline · L2/3',color=RED,fontsize=5.6)

def leading_edge(p):
    from pressure_story import t
    v=t('Verified rank of 5912 rat protein groups');en=t('Rat enrichment').set_index('name')
    s1,s2=(set(en.at[n,'leadingEdge'].split(';'))for n in ['Glycosaminoglycan metabolism','Chondroitin sulfate/dermatan sulfate metabolism'])
    data=v[['accession','symbol','moderated_t']].copy();data['rank']=data.moderated_t.rank(method='first',ascending=False).astype(int)
    d=data[data.accession.isin(s1|s2)].sort_values('rank').copy();d['GAG']=d.accession.isin(s1);d['CS_DS']=d.accession.isin(s2)
    f=panel(p,'n',d,'Identities and rank of all eight leading-edge proteins. Each column marks membership in one pathway, and the adjacent number is rank among 5,912 measured protein groups, in descending order of moderated t. No protein belongs exclusively to the CS/DS leading edge.')
    a=layer(f,[.38,.20,.40,.65]);a.set(xlim=(-.55,1.55),ylim=(len(d)-.5,-.5),yticks=range(len(d)),yticklabels=d.symbol,xticks=[0,1],xticklabels=['GAG','CS']);a.tick_params(length=0,pad=.25,labelsize=5.6);a.spines[:].set_visible(False)
    for i,row in enumerate(d.itertuples()):
        if row.CS_DS:a.hlines(i,0,1,color='#B0BDC6',lw=.65)
        for j,flag in enumerate([row.GAG,row.CS_DS]):
            a.scatter(j,i,marker='o',s=12,fc=(RED if row.CS_DS else TEAL) if flag else '#E9EDEF',lw=0)
        a.text(1.65,i,str(row.rank),fontsize=5.6,va='center',color=INK,clip_on=False)
    txt(f,.78,.88,'Rank',fontsize=5.6)

