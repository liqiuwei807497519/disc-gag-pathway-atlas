"""Dense supporting assays with shared axes and explicit measured scales."""
from compact_spatial import *
def identification(f):
    d=read('DIPPER six spatial entries').query("gene=='CHST3'").set_index('run')
    ordered=list(read('Atlas display tables/5b complete spatial background.tsv').columns[1:]);data=d.reindex(ordered)
    for j,(field,caption,cm,lo,hi) in enumerate([('log2_LFQ','log₂ LFQ','YlGnBu',24,32),('n_direct_unique','Direct peptides','BuPu',0,11)]):
        y=[.55,.15][j];a=axis(f,[.205,y,.735,.26]);m=data[field].to_numpy(float).reshape(6,11)
        cmap=__import__('matplotlib').colormaps[cm].copy();cmap.set_bad('#D1D7DA')
        a.imshow(m,cmap=cmap,aspect='auto',interpolation='nearest',vmin=lo,vmax=hi)
        a.set(xticks=[],yticks=[1,4],yticklabels=['16 y','59 y']);a.spines[:].set_visible(False);a.tick_params(length=0,pad=1,labelsize=5.6)
        a.axhline(2.5,c='white',lw=1)
        for x in [3.5,5.5,9.5]:a.axvline(x,c='white',lw=.45)
        words(f,.205,y+.305,caption,weight='bold',fontsize=5.6);words(f,.94,y+.305,f'{lo}–{hi}',ha='right',fontsize=5.6,color=SLATE)
    words(f,.21,.055,'OAF → central NP',fontsize=5.6,color=TEAL)
def decomposition(f):
    z=read('Redrawn panels/Figure 6n.tsv').dropna(subset=['Pool size','6S per dry mass']);a=axis(f,[.215,.185,.72,.60]);ink(a)
    for i,(_,r)in enumerate(z.iterrows()):
        pool,end=r['Pool size'],r['6S per dry mass'];col=PINK if r.level=='L2/3' else TEAL;a.plot([0,pool],[i,i],c='#ADC3CF',lw=2.8);a.plot([pool,end],[i,i],c=col,lw=2.8);a.scatter(end,i,marker='D',s=10,c=col,lw=0)
    a.axvline(0,c=SLATE,ls=':',lw=.6);a.set(yticks=range(len(z)),yticklabels=[x if i%2==0 or x=='L2/3' else '' for i,x in enumerate(z.level)],xlabel='log₂ NP / AF');a.invert_yaxis();a.xaxis.labelpad=.5
    words(f,.20,.909,'Pool',color=SLATE,weight='bold',fontsize=5.6);words(f,.48,.909,'◆ Final 6S',color=TEAL,weight='bold',fontsize=5.6)
def published(f):
    d=read('Pathway atlas/Cell state tests').query("signature=='R13 GAG matched' and definition=='published'")
    co=['CNP0002664','GSE165722','PRJCA014236'];states=['Published ChonNP','Published FibroNP','Published RegNP','Published ProgNP','Published CyclingNP']
    m=d.pivot(index='cohort',columns='state',values='contrast').reindex(index=co,columns=states)
    a=axis(f,[.22,.29,.73,.60]);a.imshow(m,aspect='auto',cmap=SPEC,vmin=-1,vmax=1,interpolation='nearest')
    a.set(xticks=range(5),xticklabels=['Chon','Fib','Reg','Prog','Cyc'],yticks=range(3),yticklabels=['C2664','G165','P142']);a.tick_params(length=0,labelsize=5.6,pad=.55);a.spines[:].set_visible(False)
    for r in d[d.q_group.lt(.05)].itertuples():a.scatter(states.index(r.state),co.index(r.cohort),marker='D',s=11,c='white',ec=NAVY,lw=.45)
    words(f,.23,.092,'◆ q < 0.05',color=TEAL,fontsize=5.6)

