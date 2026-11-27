"""Main and supporting graphics of the age, ancestry and turnover analyses."""
from atlas_forms import *
from age_bridge import OUT
def dset(s):return pd.read_csv(OUT/(s+'.tsv'),sep='\t')
def slot(p,k,d,legend):return panel(p,k,d,legend)
def age_profiles(p):
    dat=dset('Verified global age components');dat=dat[dat.age_start>=5].copy()
    groups=['Both','Female','Male'];hues=[INK,RED,BLUE]
    if p.n==1:
        q=dat.groupby('sex')[['cases1990','cases2023']].sum()/1e6
        f=slot(p,'l',q,'Global low-back-pain prevalence by sex in 1990 and 2023. Points give the summed age-specific estimates in Alotaibi et al., File S1, from the authors’ documented GBD 2023 global query. Values are millions of people. These published age tables provide point estimates.')
        a=layer(f,[.23,.29,.71,.49])
        for i,g in enumerate(groups):
            vals=q.loc[g].values;a.plot(vals,[i]*2,c=hues[i],lw=1);a.scatter(vals[0],i,fc='white',ec=hues[i],s=13);a.scatter(vals[1],i,c=hues[i],s=16,marker='D')
        a.set(xlim=(0,700),yticks=range(3),yticklabels=groups,xlabel='Prevalent cases (M)');a.tick_params(labelsize=5.6)
        txt(f,.22,.84,'○ 1990',fontsize=5.65);txt(f,.58,.84,'◆ 2023',fontsize=5.65)
        for key,kind in [('f','rate'),('g','cases')]:
            cap='Verified global age-specific prevalence rates per 100,000 in 2023 from the deposited Alotaibi age table (point estimates).' if kind=='rate' else 'Verified 2023 global age-specific prevalent-case counts by sex in millions. Stacked areas show the female and male components; the source table also retains the both-sexes estimate.'
            f=slot(p,key,dat[['sex','age_start','rate2023','cases2023']],cap);a=layer(f,[.11,.31,.81,.52])
            if kind=='rate':
                for g,c in zip(groups,hues):
                    z=dat[dat.sex==g];a.plot(z.age_start,z.rate2023/1000,c=c,lw=1.25,ls='--'if g=='Both'else '-')
                a.set_ylabel('Rate (10³/100k)',fontsize=5.7)
            else:
                z=dat.pivot(index='age_start',columns='sex',values='cases2023')/1e6;a.stackplot(z.index,z.Male,z.Female,colors=[BLUE,RED],alpha=.89);a.set_ylabel('Cases (M)',fontsize=5.7)
            a.set(xticks=[5,25,50,70,85,95],xlabel='Age-band start (years)');a.tick_params(labelsize=5.6);txt(f,.71,.87,'Female',color=RED,fontsize=5.6);txt(f,.86,.87,'Male',color=BLUE,fontsize=5.6)
    if p.n==2:
        both=dat[dat.sex=='Both'];fields=['growth','aging','rates'];f=slot(p,'c',dat,'Global age-specific decomposition of the 1990–2023 change in low-back-pain cases. The three aligned fields are population growth, population ageing and within-age prevalence change. Each effect is averaged over all six possible replacement orders. Bars below give net change by age and the shaded interval spans ages 50–89. Figures are derived from the documented global query in Alotaibi et al., File S1.')
        a=layer(f,[.18,.52,.77,.30]);z=both.set_index('age_start')[fields].T/1e6;lim=np.ceil(np.abs(z).to_numpy().max());im=cells(a,z,None,['Growth','Ageing','Rate'],(-lim,lim))
        a.axvline(8.5,c=INK,lw=.8);a.axvline(16.5,c=INK,lw=.8)
        for j in range(3):
            for i,x in enumerate(z.iloc[j]):
                if i in [9,12,16]:a.text(i,j,f'{x:.1f}',ha='center',va='center',fontsize=5.6,color='white'if abs(x)>.7*lim else INK)
        txt(f,.18,.9,'1990 → 2023',weight='bold');txt(f,.50,.90,'50–89 y   67.0% of net growth',weight='bold',color=RED,fontsize=7)
        b=layer(f,[.18,.21,.77,.25]);ages=both.age_start;b.axvspan(47.5,87.5,fc='#F7E1E8',zorder=0);b.bar(ages,both.net_change/1e6,width=3.7,color=np.where((ages>=50)&(ages<90),RED,TEAL));b.set(xlim=(2.5,97.5),xticks=[5,25,50,70,85,95],xlabel='Age-band start (years)',ylabel='Net cases (M)')
        scalebar(f,im,[.21,.074,.25,.013],[-lim,0,lim]);txt(f,.53,.062,'Component · million cases',fontsize=5.8)
        age=source_donors();f=slot(p,'n',age,'Age support in the human NP donor-profile series with recorded ages. Each point is a source donor profile, with horizontal lines showing the observed age span. Shading locates the 50–89 age interval highlighted in the global population analysis. Cross-source sites are not matched.')
        a=layer(f,[.24,.27,.69,.54]);a.axvspan(50,89,fc='#F7E1E8')
        for i,(g,w)in enumerate(age.groupby('source')):
            a.hlines(i,w.age.min(),w.age.max(),color='#9EAEB6',lw=.7);a.scatter(w.age,np.repeat(i,len(w)),s=9,c=TEAL,ec='white',lw=.3)
        gs=sorted(age.source.unique());a.set(yticks=range(len(gs)),yticklabels=[short(g)for g in gs],xlim=(0,95),xlabel='Donor age (years)');a.tick_params(labelsize=5.6);txt(f,.40,.87,'Human NP profiles',fontsize=5.65)
        for k in ['f','g','l']:
            if k=='f':
                z=dat.pivot(index='age_start',columns='sex',values='net_change')/1e6;yl='Δ cases (M)';cap='Signed change in global prevalent cases by age, calculated from the deposited 1990 and 2023 GBD 2023 age profiles.'
            elif k=='g':
                q=dat.assign(change=100*(dat.rate2023/dat.rate1990-1));z=q.pivot(index='age_start',columns='sex',values='change');yl='Rate Δ (%)';cap='Percentage change in global age-specific prevalence rates between the two documented endpoints.'
            else:
                q=dat.pivot(index='age_start',columns='sex',values=['cases1990','cases2023']);z=pd.DataFrame({str(y):100*q['cases'+str(y),'Female']/q['cases'+str(y),'Both']for y in [1990,2023]});yl='Female (%)';cap='Women’s share of global prevalent cases within each age band in 1990 and 2023 from the documented global data.'
            f=slot(p,k,z,cap);a=layer(f,[.13,.35,.80,.48])
            for i,g in enumerate(z.columns):
                co={'Female':RED,'Male':BLUE,'Both':INK,'1990':BLUE,'2023':RED}[g];a.plot(z.index,z[g],c=co,lw=.85,ls='--'if g in ['1990','Both']else '-');txt(f,.24+i*.19,.86,g,color=co,fontsize=5.6)
            a.set(xticks=[5,25,50,70,95],ylabel=yl);a.tick_params(labelsize=5.6)
def source_donors():return dset('Donor age inputs').query("gene=='CHST3'").drop_duplicates(['source','donor'])
def short(g):return str(g).replace('GSE','G').replace('PRJCA','P').replace('CNP','C')
def genetics(p):
    d=dset('MVP aligned stratum effects').query("rsid=='rs4148932'").set_index('ancestry')
    m=dset('MVP transancestry meta').query("rsid=='rs4148932' and subset=='all available'").iloc[0]
    f=slot(p,'m',pd.concat([d[['OR','CI_lo','CI_hi']],pd.DataFrame({'OR':[m.OR],'CI_lo':[m.CI_lo],'CI_hi':[m.CI_hi]},index=['FE'])]),'MVP Phecode 722 ancestry-specific odds ratios per rs4148932-C and inverse-variance common-effect summary. The three intervals are source 95% confidence limits aligned by allele; the summary interval uses standard errors reconstructed from those limits. The Q test measures between-stratum heterogeneity.')
    a=layer(f,[.19,.27,.73,.55]);a.axvline(1,c=G,ls=':',lw=.6)
    for i,(g,co) in enumerate(zip(['EUR','AFR','AMR','FE'],[BLUE,TEAL,GOLD,RED])):
        row=m if g=='FE' else d.loc[g];a.hlines(i,row.CI_lo,row.CI_hi,color=co,lw=1.2);a.scatter(row.OR,i,c=co,marker='D'if i==3 else 'o',s=20)
    a.set(ylim=(3.5,-.5),yticks=range(4),yticklabels=['EUR','AFR','AMR','Fixed'],xlabel='Disc disorder OR per C');a.tick_params(labelsize=5.6);txt(f,.20,.88,f'I² = {m.I2:.1f}%',fontsize=6)
    hap=dset('Phased reference haplotypes');cols=['rs4148932_C','rs4148941_A','rs1871452_A'];hap['key']=hap[cols].astype(str).agg(''.join,axis=1)
    f=slot(p,'n',hap,'Three-marker phased haplotypes in the five 1000 Genomes Phase 3 reference panels (2,504 individuals). Bit positions indicate rs4148932-C, rs4148941-A and rs1871452-A in genomic order. The 111 segment is highlighted. These are chromosome frequencies.')
    a=layer(f,[.16,.32,.79,.47]);z=hap.pivot(index='reference_panel',columns='key',values='frequency');bot=np.zeros(len(z))
    order=['111','000']+[g for g in z if g not in ['111','000']]
    for j,col in enumerate(order):
        a.barh(range(len(z)),z[col],left=bot,color=([RED,TEAL,BLUE,GOLD,PURPLE,'#90B4BB','#B4C4B5','#BDD4D8'])[j],height=.75,edgecolor='white',linewidth=.25);bot+=z[col]
    a.set(yticks=range(len(z)),yticklabels=z.index,xlim=(0,1),xlabel='Phased chromosome fraction');a.tick_params(labelsize=5.6);txt(f,.19,.87,'111',color=RED,weight='bold');txt(f,.37,.87,'000',color=TEAL,weight='bold');txt(f,.57,.87,'Other types',fontsize=5.6)
def donor(p):
    z=dset('Cohort age associations').query("gene=='CHST3'");f=slot(p,'m',z,'CHST3 RNA–age rank associations in five cohorts. Open symbols are crude correlations; filled symbols use age and expression ranks centred within each severity category. The connecting segments show the effect of that adjustment. Each eligible profile contributes once per source.')
    a=layer(f,[.28,.30,.65,.48]);a.axvline(0,color=G,ls=':',lw=.5)
    for i,v in enumerate(z.itertuples()):a.hlines(i,v.crude_rho,v.within_grade_rho,color=G,lw=.6);a.scatter(v.crude_rho,i,fc='white',ec=BLUE,s=17);a.scatter(v.within_grade_rho,i,c=TEAL,s=15)
    a.set(xlim=(-1,1),xticks=[-1,0,1],yticks=range(len(z)),yticklabels=z.source.map(short),xlabel='Age–CHST3 rank ρ');a.tick_params(labelsize=5.6);txt(f,.18,.86,'○ Crude',color=BLUE,fontsize=5.6);txt(f,.52,.86,'● Within grade',color=TEAL,fontsize=5.6)
def turnover(p):
    d=dset('Human turnover feasibility');f=slot(p,'l',d,'For each of seven human disc levels, the open interval between the measured 4S and 6S folds bounds the NP-to-AF synthesis input required at steady state if each isomer has the same loss constant in NP and AF. The filled diamond uses the in-vitro HYAL1 selectivity scenario. These are conditional input requirements.')
    a=layer(f,[.23,.29,.72,.52]);z=d[d.anchor=='HYAL1'];a.axvline(1,c=G,ls=':',lw=.6)
    for i,row in enumerate(z.itertuples()):
        a.hlines(i,row.input_lower_limit,row.input_upper_limit,color=G,lw=1.0);a.scatter(row.required_relative_input_shared_rates,i,c=RED if row.level=='L2/3' else TEAL,s=16,marker='D')
    a.set(yticks=[0,3,6],yticklabels=z.level.iloc[[0,3,6]],xlabel='Required NP/AF input',xlim=(.7,6));a.tick_params(labelsize=5.6)
    h=145/16.9;allz=dset('Turnover trajectories');z=allz[np.isclose(allz.loss4_over_loss6,h)&allz.scenario.isin(['Pool clamped','Input and 4S capacity ×1.5'])];f=slot(p,'m',z,'Conditional turnover after a step to 75% of baseline effective 6S capacity. Solid curves show the two mono-sulfated products when chain input and 4S capacity each rise 1.5-fold. Dotted curves clamp the total mono-sulfated pool while 4S capacity stays at baseline. Time is in units of 1/k4. The HYAL1 scenario sets k4/k6 to 145/16.9.')
    a=layer(f,[.19,.31,.74,.48])
    for name,sub in z.groupby('scenario'):
        for ep,col in [('six',TEAL),('four',RED)]:a.plot(sub.dimensionless_time_k4t,sub[ep]/sub[ep].iloc[0],c=col,ls=':'if name=='Pool clamped'else'-',lw=1.2)
    a.axhline(1,c=G,lw=.45);a.set(xlabel='Model time · k₄t',ylabel='Fold amount');a.tick_params(labelsize=5.6);txt(f,.22,.86,'6S',color=TEAL,weight='bold');txt(f,.40,.86,'4S',color=RED,weight='bold')
    st=dset('Turnover steady states');z=st[np.isclose(st.loss4_over_loss6,h)&st.scenario.isin(['Pool clamped','Input unchanged','Input and 4S capacity ×1.5'])]
    f=slot(p,'n',z,'Conditional outcomes of the same three perturbations at steady state, relative to unperturbed baseline. Tile colours and values show 6S:4S, mono-sulfated pool, fixed-water charge concentration and water-volume ratio under the specified mechanical restraint. These are model predictions.')
    vals=z.set_index('scenario').loc[['Pool clamped','Input unchanged','Input and 4S capacity ×1.5']];m=pd.DataFrame({'6S:4S':vals.relative_ratio,'Pool':vals.relative_pool,'FCD':vals.conditional_FCD_equiv_M/.2,'Water':vals.conditional_relative_water})
    a=layer(f,[.29,.29,.66,.52]);im=cells(a,np.log2(m),list(m),['Clamp','Input 1×','Input 1.5×'],(-1,1));a.tick_params(labelsize=5.6)
    for i in range(3):
        for j in range(4):a.text(j,i,f'{m.iloc[i,j]:.2f}',ha='center',va='center',fontsize=5.6,color='white' if m.iloc[i,j]<.6 else INK)
    txt(f,.24,.88,'Conditional fold change',fontsize=5.75)

