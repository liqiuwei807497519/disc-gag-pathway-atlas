"""Variable and specimen keys placed on the data after removal of panel headings."""
from studio import *
from details import fresh,value
def national_quadrants(p):
    f=fresh(p,'c',True);v=value(2,'c');x=v.n_relative_change_pct.to_numpy();y=v.r_relative_change_pct.to_numpy()
    a=f.add_axes([.155,.19,.675,.60]);top=f.add_axes([.155,.815,.675,.095],sharex=a);right=f.add_axes([.847,.19,.105,.60],sharey=a)
    a.set_xscale('symlog',linthresh=25);xx=(min(-55,x.min()*1.1),x.max()*1.25);yy=(min(-30,y.min()-2),max(30,y.max()+2));a.set_xlim(xx);a.set_ylim(yy)
    palette={(-1,1):Y,(1,1):R,(-1,-1):B,(1,-1):C}
    for (sx,sy),col in palette.items():
        take=(np.sign(x)==sx)&(np.sign(y)==sy)
        xlim=(xx[0],0)if sx<0 else(0,xx[1]);ylim=(yy[0],0)if sy<0 else(0,yy[1])
        a.fill_between(xlim,ylim[0],ylim[1],color=col,alpha=.075,lw=0,zorder=-2)
        a.scatter(x[take],y[take],s=12,color=col,ec='white',lw=.30,alpha=.87)
        if take.any():
            a.text(.018 if sx<0 else .98,.965 if sy>0 else .035,str(take.sum()),transform=a.transAxes,ha='left' if sx<0 else 'right',va='top' if sy>0 else 'bottom',weight='bold',fontsize=8.1,color=col)
    boundary=(x==0)|(y==0)
    if boundary.any():a.scatter(x[boundary],y[boundary],c=G,s=11)
    a.axvline(0,color=G,lw=.55);a.axhline(0,color=G,lw=.55)
    a.set(xlabel='Change in prevalent-case count (%)',ylabel='Change in standardized prevalence (%)')
    tr=a.xaxis.get_transform();edges=tr.inverted().transform(np.linspace(*tr.transform(np.array(xx)),28));top.hist(x,bins=edges,color='#536C82',rwidth=.86)
    right.hist(y,bins=np.linspace(*yy,24),color='#667E89',orientation='horizontal',rwidth=.86)
    for mm in [top,right]:mm.axis('off')
    f.text(.16,.069,'Quadrant values count countries and territories',fontsize=6.05,color=G)
    f.text(.16,.026,'165 of 204: more cases, lower standardized prevalence',fontsize=6.4,weight='bold',color=C)
def apply(p):
    n=p.n
    if n==2:national_quadrants(p)
    axis=lambda k:p.tiles[k][0].axes[0]
    if n==1:
        axis('e').set_ylabel('SDI');axis('l').set_xlabel('Global cases (millions)')
    if n==2:
        axis('b').set_xlabel('2010–2023 change (%)');axis('e').set_xlabel('2023 rank − 1990 rank');axis('h').set_xlabel('SDI');axis('j').set_ylabel('Additional cases (millions)')
    if n==3:
        axis('g').set_xlabel('Reporter activity (C = 1)');axis('k').set_xlabel('rs1871452-T odds ratio')
    if n==4:
        p.tiles['c'][0].axes[-1].set_xlabel('CHST3+ ACAN+ density / maximum',fontsize=6)
        axis('g').set_ylabel('CHST3, NP − AF');axis('h').set_xlabel('Disease − control score')
    if n==5:
        axis('f').set_ylabel('CHST3 (10⁸ a.u.)');axis('k').set_xlabel('Clinical severe − mild');axis('l').set_ylabel('ACAN domain')
    if n==6:
        axis('b').set_xlabel('Mono-6S (nmol/mg dry)');axis('c').set_xlabel('Mono-4S (nmol/mg dry)');axis('d').set_xlabel('L2/3 NP / AF (fold)');axis('l').set_ylabel('6S:4S, NP / AF')
    if n==7:
        axis('a').set_ylabel('Activity (pmol/mg/h)');axis('b').set_ylabel('Product (pmol/mg)')
        axis('d').set_ylabel('Δ from mock (%)')
        for k,enz in [('e','B3GALT6'),('f','B3GAT3')]:
            axis(k).set_ylabel(enz+' rate\n(nmol/min/mg)')
        axis('k').set_ylabel('Apparent Km (µM)')
    if n==8:
        axis('e').set_ylabel('Precursor log2 change');axis('i').set_xlabel('NES · area = pathway size')
    if n==9:
        axis('d').set_ylabel('Experimental pairs');axis('h').set_xlabel('SPAM1 rate / HA');axis('i').set_xlabel('MRI ρ (n sites)');axis('k').set_ylabel('HYAL1 − type I collagen\n(log2 LFQ)')

