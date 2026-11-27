from expanded_tools import *
def finish(p):
    if p.n==4:
        f=fresh(p,'j',True);m=pd.read_csv(SRC/'Panel values/Figure 4j.tsv',sep='\t',index_col=0);a=f.add_axes([.13,.25,.70,.72]);im=mesh(a,m,-1,1,cmap=BAL)
        a.set_yticks(range(len(m)),m.index,fontsize=5.6);a.set_xticks(range(len(m.columns)),m.columns,rotation=25,ha='right',rotation_mode='anchor',fontsize=5.6)
        cb=f.colorbar(im,cax=f.add_axes([.873,.32,.015,.55]),ticks=[-1,0,1]);cb.ax.tick_params(labelsize=5.6,pad=.35,length=.5);cb.set_label('ρ',fontsize=5.6,labelpad=.1)
    if p.n==8:
        f=fresh(p,'k',True);m=pd.read_csv(SRC/'Panel values/Figure 8k.tsv',sep='\t',index_col=0);a=f.add_axes([.26,.18,.52,.78]);im=mesh(a,m,-5,5,cmap=BAL);a.set_yticks(range(len(m)),m.index,fontsize=5.6);a.set_xticks(range(3),m.columns,fontsize=5.6)
        cb=f.colorbar(im,cax=f.add_axes([.83,.29,.025,.54]),ticks=[-5,0,5]);cb.ax.tick_params(labelsize=5.5,pad=.2,length=.4)
        a=fresh(p,'l');v=pd.read_csv(SRC/'Panel values/Figure 8l.tsv',sep='\t',index_col=0).iloc[:,0].sort_values()
        a.bar(range(len(v)),v,color=np.where(v>=0,HOT,OCEAN),width=.65);a.axhline(0,c=G,lw=.4);a.set_xticks(range(len(v)),v.index,rotation=43,ha='right',rotation_mode='anchor',fontsize=5.6);a.set_ylabel('Δ log2 LFQ',fontsize=5.6)
    if p.n=='S1':p.tiles['d'][0].axes[0].set_xlabel('Direct peptides · day 7',fontsize=5.6)

