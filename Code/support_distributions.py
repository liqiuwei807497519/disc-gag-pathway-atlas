from studio import *
from details import fresh
def backgrounds(p):
    f=fresh(p,'e',True);d=t('Protein background contrasts');target=d[d.accession=='Q7LGC8'].iloc[0]
    controls=d[(d.eligible==True)&(d.accession!='Q7LGC8')]
    sets=[('All eligible',controls,B),('Abundance-matched',controls[controls.matched_rank<=100],C)]
    assert [len(x)for _,x,_ in sets]==[249,100]
    a=f.add_axes([.15,.39,.79,.52]);hist=f.add_axes([.15,.16,.79,.17],sharex=a)
    lim=[min(controls.two_spine_effect.min(),target.two_spine_effect),max(controls.two_spine_effect.max(),target.two_spine_effect)]
    bins=np.linspace(*lim,29)
    for lab,q,col in sets:
        v=np.sort(q.two_spine_effect);a.step(v,100*np.arange(1,len(v)+1)/len(v),where='post',c=col,lw=1.3,label=f'{lab} ({len(v)})')
        n,edges=np.histogram(v,bins=bins);hist.stairs(100*n/len(v),edges,fill=True,color=col,alpha=.22,lw=.7);hist.stairs(100*n/len(v),edges,color=col,lw=.7)
    for ax in [a,hist]:ax.axvline(target.two_spine_effect,c=R,lw=.9,ls='--')
    a.set(ylabel='Cumulative (%)',yticks=[0,50,100]);a.tick_params(labelbottom=False);a.legend(loc='lower right',fontsize=5.7)
    a.annotate(f'CHST3 {target.two_spine_effect:+.2f}',(target.two_spine_effect,92),xytext=(-4,1),textcoords='offset points',ha='right',color=R,fontsize=6.7,weight='bold')
    hist.set(xlabel='Equal-spine median contrast (log2)',ylabel='Per bin (%)');hist.yaxis.set_major_locator(MaxNLocator(2))
def influence(p):
    f=fresh(p,'c',True);a=f.add_axes([.24,.18,.70,.70]);v=t('Donor verification').query("target=='ACAN'")
    loo=t('Donor deletions').query("target=='ACAN'");a.axvline(0,c=G,ls=':',lw=.65)
    for j,row in enumerate(v.itertuples()):
        sub=loo[loo.cohort==row.cohort].rho.dropna().sort_values()
        if not np.isfinite(row.rho):a.text(0,j,'NE',va='center',c=G,fontsize=6);continue
        a.hlines(j,row.LOO_min,row.LOO_max,color='#85A9AB',lw=1.4)
        if len(sub):a.scatter(sub,j+np.linspace(-.18,.18,len(sub)),s=11,c=C,edgecolor='white',lw=.35)
        a.scatter(row.rho,j,s=23,c=R,marker='D',ec='white',lw=.4,zorder=4)
    a.set(yticks=range(len(v)),yticklabels=[f"{x.removeprefix('GSE')} ({int(n)})"for x,n in zip(v.cohort,v.n)],xlim=(-.55,1.08),ylim=(len(v)-.6,-.5),xlabel='CHST3–ACAN Spearman ρ')
    f.text(.24,.92,'◆ Full cohort',fontsize=6.05,color=R);f.text(.54,.92,'● One donor omitted',fontsize=6.05,color=C)
def peptide(p):
    f=fresh(p,'e',True);a=f.add_axes([.22,.19,.70,.67]);d=t('Direct peptide level checks').query('min_sequences==2').copy()
    assert len(d)==6;d['spine']=pd.Categorical(d.spine,categories=['young','aged'],ordered=True);d=d.sort_values(['spine','level']);a.axvline(0,c=G,ls=':',lw=.65);a.axhspan(2.5,5.55,fc='#FBEFF0',zorder=-2)
    for i,row in enumerate(d.itertuples()):
        if not np.isfinite(row.raw_log2_ratio):a.text(0,i,'NE',c=G,ha='center',va='center',fontsize=6.25);continue
        v,w=row.raw_log2_ratio,row.relative_log2_ratio;a.hlines(i,min(v,w),max(v,w),color='#758B90',lw=1.1)
        a.scatter(v,i,fc='white',ec=G,s=24,lw=.8);a.scatter(w,i,fc=C,ec='white',s=25,marker='D',lw=.4,zorder=4)
    a.set(yticks=range(6),yticklabels=[('16 y'if row.spine=='young'else '59 y')+' · '+row.level for row in d.itertuples()],ylim=(5.6,-.6),xlabel='Central NP − outer AF (log2)')
    f.text(.25,.91,'○ Raw',fontsize=6.3,color=G);f.text(.44,.91,'◆ Background-centred',fontsize=6.3,color=C)

