"""Binding specificity and conditional charge–hydration surfaces."""
from compact_spatial import *
from matplotlib.ticker import ScalarFormatter,NullLocator
def binding_sets(f):
    w=read('GAG partner map');ls=['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate']
    z=w[w.ligand.isin(ls)].drop_duplicates(['gene','ligand'])
    m=z.assign(hit=1).pivot(index='gene',columns='ligand',values='hit').reindex(columns=ls).fillna(0).astype(int)
    patterns=sorted(set(map(tuple,m.to_numpy())),key=lambda x:(-sum((m.to_numpy()==x).all(axis=1)),-sum(x),x))
    ct=[sum((m.to_numpy()==x).all(axis=1)) for x in patterns]
    top=axis(f,[.22,.53,.70,.27]);top.bar(range(len(patterns)),ct,color=[TEAL if sum(x)==3 else '#7C9DAF' for x in patterns]);top.set(xlim=(-.6,len(ct)-.4),ylim=(0,max(ct)*1.32),xticks=[],yticks=[]);top.spines[:].set_visible(False)
    for j,c in enumerate(ct):top.text(j,c+.04,str(c),ha='center',va='bottom',fontsize=5.6,color=NAVY)
    b=axis(f,[.22,.13,.70,.28]);b.set(yticks=[0,1,2],yticklabels=['CS-A','DS','HS'],xticks=[],xlim=top.get_xlim(),ylim=(2.5,-.5));b.tick_params(length=0,pad=.4,labelsize=5.6);b.spines[:].set_visible(False)
    for j,pat in enumerate(patterns):
        ids=np.flatnonzero(pat);b.scatter([j]*3,range(3),c=PALE,s=7,lw=0);b.plot([j,j],[min(ids),max(ids)],c=SLATE,lw=.7);b.scatter([j]*len(ids),ids,s=11,c=TEAL if len(ids)==3 else NAVY,lw=0)
    return z,'Counts show distinct proteins for each observed combination of experimentally indexed CS-A, DS and HS ligand classes. Connected dots identify the classes in each exact intersection.'
def charge(tag,f):
    d=read('Age and turnover/Conditional swelling grid');w=d[np.isclose(d.loss4_over_loss6,145/16.9)&(d.scenario=='Input and 4S capacity ×1.5')]
    if tag=='9j':
        z=w[w.restraint_kPa==300].copy();m=z.pivot(index='charge_fraction_in_model',columns='reference_FCD_M',values='fixed_water_pressure_kPa').sort_index(ascending=False)
        a=axis(f,[.21,.25,.73,.54]);a.imshow(m,cmap='YlGnBu',aspect='auto',vmin=0,vmax=m.max().max(),interpolation='nearest');a.set(xticks=range(3),xticklabels=[f'{v:.1f}'for v in m.columns],yticks=range(3),yticklabels=[f'{v:g}'for v in m.index],xlabel='Reference FCD (M)');a.tick_params(length=0,pad=.4,labelsize=5.6);a.spines[:].set_visible(False)
        for (i,j),v in np.ndenumerate(m.to_numpy()):a.text(j,i,f'{v:.0f}',ha='center',va='center',fontsize=5.6,color='white' if v>m.max().max()*.54 else NAVY)
        words(f,.19,.9,'Charge share  /  kPa',fontsize=5.7,weight='bold')
        return z,'Fixed-water ideal Donnan pressure (kPa, printed values) across three reference fixed-charge concentrations and three fractions of reference charge attributable to the modelled polymers. Rows are charge fractions. The stipulated bath contains 0.15 M monovalent salt.'
    z=w[np.isclose(w.reference_FCD_M,.2)].copy();a=axis(f,[.27,.27,.66,.49]);ink(a)
    for i,(fr,g)in enumerate(z.groupby('charge_fraction_in_model')):
        g=g.sort_values('restraint_kPa');a.plot(g.restraint_kPa,100*(g.relative_water_volume-1),color=[BLUE,TEAL,PINK][i],marker=['o','D','s'][i],ms=2.6,lw=1.1)
    a.set(xscale='log',xticks=[100,300,900],xlabel='Restraint (kPa)',ylabel='Water Δ (%)');a.xaxis.set_major_formatter(ScalarFormatter());a.xaxis.set_minor_locator(NullLocator())
    for i,(v,c) in enumerate([('0.25',BLUE),('0.60',TEAL),('1.00',PINK)]):words(f,.25+i*.23,.90,v,color=c,fontsize=5.6,weight='bold')
    return z,'Equilibrium water-volume change versus mechanical restraint, at reference charge 0.2 mol/L. The three curves give the indicated fractions of total fixed charge attributable to the modelled pool. These are conditional model predictions.'

