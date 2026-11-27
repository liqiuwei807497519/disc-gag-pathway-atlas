"""Keep donors as the replication unit in a cell-state map and effect distributions."""
from compact_spatial import *
from matplotlib import colors
CO=['GSE230809','GSE153066','GSE165722','GSE244889','GSE251686','CNP0002664','PRJCA014236']
LAB=['230809','153066','165722','244889','251686','C2664','P14236']
ST=['Matrix cartilage','Fibrotic matrix','Inflammatory stress','Hypertrophic','Cycling']
def state_map(f):
    tests=read('Pathway atlas/Cell state tests');v=tests[(tests.signature=='R13 GAG matched') & tests.state.isin(ST)]
    donors=read('Pathway atlas/Donor state comparisons');donors=donors[donors.signature=='R13 GAG matched']
    m=v.pivot(index='state',columns='cohort',values='contrast').reindex(index=ST,columns=CO)
    ax=axis(f,[.19,.568,.77,.285]);ax.imshow(m,cmap=SPEC,aspect='auto',interpolation='nearest',vmin=-1,vmax=1)
    ax.set_xticks([]);ax.set_yticks(range(5),['Cartilage','Fibrotic','Stress','Hypertrophic','Cycling']);ax.tick_params(length=0,pad=2,labelsize=5.6)
    ax.spines[:].set_visible(False);ax.axvline(5.5,c='white',lw=2.0)
    for rr in v[v.q_group.lt(.05)].itertuples():ax.scatter(CO.index(rr.cohort),ST.index(rr.state),marker='D',c='white',ec=NAVY,lw=.45,s=16)
    for i,co in enumerate(CO):
        words(f,.19+.77*(i+.5)/7,.884,LAB[i],ha='center',fontsize=5.6)
    words(f,.19,.953,'Cartilage-matrix',color=TEAL,weight='bold',fontsize=7.4);words(f,.53,.953,'Six NP cohorts positive',fontsize=6.1)
    bx=axis(f,[.19,.18,.77,.275]);ink(bx);bx.axhline(0,c='#9AABB4',ls=':',lw=.7)
    for i,co in enumerate(CO):
        for k,(st,col) in enumerate(zip(ST[:2],[TEAL,PINK])):
            q=donors[(donors.cohort==co)&(donors.state==st)].sort_values('contrast').contrast.to_numpy();x=i+(-.185 if k==0 else .185)
            if len(q):
                bx.vlines(x,np.min(q),np.max(q),color=col,lw=.55,alpha=.60)
                jitter=.076*np.sin(2.39996*np.arange(len(q)))
                bx.scatter(x+jitter,q,s=9,c=col,ec='white',lw=.25,zorder=4);bx.scatter(x,np.mean(q),marker='_',s=60,c=NAVY,lw=1.1,zorder=5)
    bx.set(xlim=(-.52,6.52),xticks=range(7),xticklabels=LAB,ylabel='Donor score Δ');bx.grid(axis='y',lw=.27,color=PALE)
    words(f,.20,.50,'● Cartilage',color=TEAL,weight='bold');words(f,.46,.50,'● Fibrotic',color=PINK,weight='bold');words(f,.73,.50,'◆ q < 0.05',fontsize=5.6)
    cb=axis(f,[.2,.063,.23,.016]);cb.imshow([np.linspace(-1,1,120)],cmap=SPEC,aspect='auto');cb.axis('off');words(f,.46,.069,'−1   to   +1   ·  scDRS contrast',fontsize=5.6)

