"""Matrix interaction measurements and steady-state panels from archived input tables."""
import numpy as np,pandas as pd
from matplotlib.colors import ListedColormap
from edition_panels import read,write,TEAL,PINK,BLUE,LIGHT,GREY,INK
age='Age and turnover/'
def model(tag,f,a):
    d=read(age+'Human turnover feasibility');base=read(age+'Turnover steady states')
    st=base[np.isclose(base.loss4_over_loss6,145/16.9)].copy()
    if tag in ['8k','8l','8m','8n','8o']:
        d=read('GAG partner map')
        if tag=='8k':
            w=d[d.ligand.isin(['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate'])];z=w.groupby('gene').ligand.nunique().value_counts().reindex([1,2,3],fill_value=0)
            a.bar(z.index,z,color=[LIGHT,TEAL,BLUE]);a.set(xticks=[1,2,3],xlabel='Ligand classes per protein',ylabel='Proteins');cap='Number of matrix proteins with experimental records for one, two or all three of CS-A, DS and HS.'
        elif tag=='8l':
            z=d.drop_duplicates('gene');a.axhline(0,c=GREY,lw=.5);a.axvline(0,c=GREY,lw=.5);a.scatter(z.young_NP_minus_OAF,z.older_NP_minus_OAF,c=TEAL,s=12);a.set(xlabel='16 y · NP − outer AF',ylabel='59 y · NP − outer AF');cap='Spatial abundance contrasts of ligand-binding proteins in each reference spine, in log₂ LFQ units.'
        elif tag=='8m':
            z=d.groupby(['ligand','interaction_type']).gene.nunique().unstack(fill_value=0);z.index=['CS-A' if 'Chondroitin' in x else 'DS' if 'Dermatan' in x else 'HA' if x=='Hyaluronan' else 'HS' if x=='Heparan sulfate' else 'Heparin' for x in z.index]
            z.plot.barh(stacked=True,ax=a,color=[TEAL,LIGHT,BLUE],legend=False,width=.65);a.set(xlabel='Recorded gene–ligand pairs',ylabel='');cap='Interaction records grouped by experimental evidence class. The stacked segments follow direct interaction, other experimental and physical association entries.'
        elif tag=='8n':
            d=read(age+'Human aggrecan turnover');x=np.arange(len(d));a.errorbar(x,d.reported_A1_half_life_years,yerr=d.reported_plus_minus_years,fmt='o',ms=4,c=TEAL);a.set(xticks=x,xticklabels=[r.tissue_status[:3]+' '+r.region for r in d.itertuples()],ylabel='A1 half-life (years)');cap='Published aspartate-racemization estimates of aggrecan A1 half-life by disc tissue and clinical category. Error bars retain the published uncertainties.'
        else:
            z=d.groupby('ligand').agg(proteins=('gene','nunique'),median_NP=('NP_sites','median'));a.scatter(z.proteins,z.median_NP,c=[TEAL,BLUE,PINK,GREY,INK],s=22)
            for nm,r in z.iterrows():
                short={'Chondroitin Sulfate A':'CS-A','Dermatan Sulfate':'DS','Heparan sulfate':'HS','Heparin':'Hep','Hyaluronan':'HA'}[nm]
                a.annotate(short,(r.proteins,r.median_NP),xytext=(1,4 if short in ['HS','Hep','CS-A'] else -7),textcoords='offset points',fontsize=5.8)
            a.set(xlabel='Distinct indexed proteins',ylabel='Median central sites');a.margins(x=.22,y=.45);cap='Ligand coverage in the binding catalogue compared with central-site proteomic detection. A catalogue association alone does not measure binding within disc tissue.'
    elif tag=='9o':
        z=d[d.level=='L2/3'].set_index('anchor');r=z.loc['Equal loss'];four=r.four_fold;six=r.six_fold;ratio=six/four
        a.remove();a=f.add_axes([.13,.22,.80,.65])
        xp=np.linspace(.22,1.22,170);yp=np.linspace(.4,6.4,165);X,Y=np.meshgrid(xp,yp)
        # x is normalized allocation, not relative enzyme abundance.
        cls=np.where(X>=1,2,np.where(X*Y>1,1,0))
        a.pcolormesh(X,Y,cls,cmap=ListedColormap(['#D6E5F2','#F4C9D7','#D9E7E6']),shading='auto',rasterized=True)
        a.plot(xp,1/xp,c=INK,lw=1.2);a.axvline(1,c=GREY,ls=':',lw=.7)
        for i,(nm,r) in enumerate(z.iterrows()):
            y=r.required_relative_input_shared_rates;x=six/y;a.scatter(x,y,s=25,c=[INK,PINK,TEAL][i],marker=['o','D','s'][i],edgecolors='white',linewidth=.5)
        a.text(.35,.90,'6S rises · ratio falls',transform=a.transAxes,color=PINK,weight='bold');a.text(.05,.12,'6S falls',transform=a.transAxes,color=BLUE);a.text(.61,.25,'J₁/J₀ = p₀/p₁',transform=a.transAxes,fontsize=7)
        a.set(xlabel='Relative 6S allocation (p₁/p₀)',ylabel='Relative chain input (J₁/J₀)',xlim=(xp.min(),xp.max()),ylim=(yp.min(),yp.max()))
        d=z.reset_index().assign(relative_allocation=lambda w:six/w.required_relative_input_shared_rates);cap='Analytical phase boundary for steady 6S inventory under fixed regional loss. In the shaded central region the allocation to 6S decreases but its absolute amount rises. L2/3 estimates are shown for equal, HYAL1-like and SPAM1-like loss selectivity; each uses the same measured amount ratios.'
    elif tag=='9a':
        d=d[d.anchor=='Equal loss'];xx=np.arange(len(d));a.vlines(xx,d.input_lower_limit,d.input_upper_limit,color=LIGHT,lw=4);a.scatter(xx,d.six_fold,s=17,c=TEAL);a.scatter(xx,d.four_fold,s=17,c=PINK,marker='s');a.set(xticks=xx,xticklabels=d.level,ylabel='NP / AF dry-mass amount');a.axhline(1,c=GREY,lw=.6);cap='Observed 6S and 4S folds across paired anatomical levels set the limiting values of total input in the shared-loss model. Teal circles denote 6S and pink squares denote 4S.'
    elif tag=='9b':
        z=base[base.scenario=='Unperturbed'];d=z;a.scatter(z.loss4_over_loss6,z.baseline_flux6_fraction,c=TEAL);a.set(xlabel='Assumed k₄/k₆',ylabel='Initial 6S flux share',ylim=(0,1));cap='Initial fraction of production entering the 6S pool, inferred from the same AF stock ratio under three enzyme selectivity assumptions.'
    elif tag=='9c':
        z=st[~st.scenario.str.contains('limited')];d=z;y=np.arange(len(z));a.hlines(y,z.baseline_flux6_fraction,z.perturbed_flux6_fraction,color=LIGHT,lw=2);a.scatter(z.perturbed_flux6_fraction,y,c=PINK);a.set(yticks=y,yticklabels=['Baseline','Pool clamp','Fixed J','J ×1.5'],xlabel='6S flux share after perturbation');cap='The inferred allocation of precursor to 6S under each prespecified turnover scenario with HYAL1-like selectivity.'
    elif tag=='9d':
        z=d[d.level=='L2/3'];a.scatter(z.relative_common_loss_if_input_unchanged,[0,1,2],c=BLUE);a.axvline(1,c=GREY,lw=.5);a.set(yticks=[0,1,2],yticklabels=z.anchor,xlabel='Required regional loss · NP/AF');d=z;cap='Ratio of region-specific clearance required to preserve fixed supply while attaining the observed L2/3 stocks.'
    elif tag=='9e':
        d=st;w=st[st.scenario.str.contains('limited')];a.bar([0,1],w.relative_pool,color=[TEAL,BLUE]);a.set(xticks=[0,1],xticklabels=['B3GALT6','B3GAT3'],ylabel='Model pool / baseline');cap='Illustrative relative polymer stocks when the isolated linker assay fold is imposed as a supply constraint. These are scenario outputs.'
    elif tag=='9i':
        d=base[base.scenario.eq('Input and 4S capacity ×1.5')];a.plot(d.loss4_over_loss6,d.relative_mixture_half_time,c=PINK,marker='D',ms=3);a.set(xlabel='Assumed k₄/k₆',ylabel='Relative mixture t½');a.axhline(1,c=GREY,lw=.5);cap='Change in mixture half-life in the increased-input scenario across the three loss-selectivity values. Time is relative to each corresponding baseline.'
    elif tag=='9j':
        d=read(age+'Conditional swelling grid');d=d[np.isclose(d.loss4_over_loss6,145/16.9)&(d.restraint_kPa==300)&(d.charge_fraction_in_model==.6)&(d.scenario=='Input and 4S capacity ×1.5')];a.plot(d.reference_FCD_M,d.fixed_water_pressure_kPa,c=BLUE,marker='o',ms=3);a.set(xlabel='Reference charge (mol/L)',ylabel='Ideal pressure (kPa)');cap='Ideal Donnan pressure as the reference fixed charge varies, at fixed water volume and 0.15 M bath salt.'
    elif tag=='9k':
        d=read(age+'Conditional swelling grid');d=d[np.isclose(d.loss4_over_loss6,145/16.9)&(d.reference_FCD_M==.2)&(d.charge_fraction_in_model==.6)&(d.scenario=='Input and 4S capacity ×1.5')];a.plot(d.restraint_kPa,100*(d.relative_water_volume-1),c=TEAL,marker='o',ms=3);a.set(xlabel='Restraint modulus (kPa)',ylabel='Water-volume Δ (%)');cap='Predicted equilibrium water-volume change against mechanical restraint. The baseline charge fraction is 0.6.'
    elif tag=='9l':
        d=read(age+'Human NP charge benchmarks');y=np.arange(len(d));a.hlines(y,d.reported_FCD_lower_mequiv_per_g,d.reported_FCD_upper_mequiv_per_g,color=BLUE,lw=2);a.scatter(d.reported_FCD_lower_mequiv_per_g,y,s=15,c=BLUE);a.set(yticks=y,yticklabels=d.source_description,xlabel='Reported fixed charge (mEq/g)');cap='Human fixed-charge density benchmarks retain their tissue mass denominator. Model charge per water volume is reported separately.'
    elif tag=='9m':
        w=read(age+'Turnover parameter grid');d=w[np.isclose(w.loss4_over_loss6,145/16.9)&np.isclose(w.factor_6,.75)&np.isclose(w.factor_4,1)]
        for x,z in d.groupby('initial_ratio'):a.plot(z.supply,z.relative_six,marker='o',ms=2,lw=.8,label=f'{x:.1f}')
        a.axhline(1,c=GREY,ls=':');a.set(xlabel='Input / baseline',ylabel='6S / baseline');a.legend(fontsize=5.6,title='Initial 6S:4S',title_fontsize=5.6);cap='The 6S response to supply varies with the starting composition even at equal relative enzyme perturbation.'
    elif tag=='9n':
        d=st;xx=np.arange(4);v=st.iloc[:4];a.plot(xx,v.relative_pool,'o-',color=TEAL,ms=3,label='Total');a.plot(xx,v.relative_ratio,'s--',color=PINK,ms=3,label='6S:4S');a.set(xticks=xx,xticklabels=['Base','Clamp','J 1×','J 1.5×'],ylabel='Relative to baseline');a.legend(fontsize=5.6,ncol=2);cap='Total stock and positional ratio respond differently across the HYAL1-like scenarios.'
    else:raise KeyError(tag)
    return write(tag,d),cap

