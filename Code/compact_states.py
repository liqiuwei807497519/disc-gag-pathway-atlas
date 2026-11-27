"""Sample-resolved support panels for cell states, perturbations and matrix binding."""
from compact_spatial import *
def correlation_orbit(f):
    d=read('Workbook MRI sensitivity');genes=['CHST3','ACAN','COL2A1','DCN','HAPLN1','LUM']
    base=d[d.excluded_level=='none'].set_index('gene').loc[genes]
    # Three omission estimates per protein are visible on the adjusted spoke.
    a=f.add_axes([.12,.23,.64,.58],projection='polar');a.set_theta_direction(-1);a.set_theta_offset(np.pi/2)
    lim0=-.60;lim1=.82;theta=np.arange(6)*2*np.pi/6
    def vv(x):return np.asarray(x)-lim0
    t=np.linspace(0,2*np.pi,180)
    for r in [-.3,0,.3,.6]:a.plot(t,np.full_like(t,r-lim0),c='#AEBFC5' if r==0 else '#E5EBEC',lw=.65 if r==0 else .4,zorder=0)
    a.spines['polar'].set_visible(False);a.grid(False);a.set_yticks([]);a.set_xticks([]);a.set_ylim(0,lim1-lim0)
    for i,ang in enumerate(theta):
        a.plot([ang,ang],[0,lim1-lim0],color='#D2DEE1',lw=.45,zorder=0)
        z=d[(d.gene==genes[i])&(d.excluded_level!='none')]
        a.scatter(np.full(len(z),ang),vv(z.adjusted_partial_rank_r),s=5,c='#949DA9',alpha=.78,zorder=2)
        a.text(ang,1.30,genes[i],fontsize=5.6,ha='left' if 0<ang<np.pi else 'right' if ang>np.pi else 'center',va='center',color=TEAL if i==0 else NAVY,weight='bold' if i==0 else 'normal',clip_on=False)
    for vals,c,sty in [(base.marginal_rho,BLUE,'--'),(base.adjusted_partial_rank_r,TEAL,'-')]:
        r=vv(vals);a.fill(np.r_[theta,theta[0]],np.r_[r,r[0]],color=c,alpha=.08);a.plot(np.r_[theta,theta[0]],np.r_[r,r[0]],c=c,ls=sty,lw=1);a.scatter(theta,r,c=c,s=6,zorder=4)
    words(f,.68,.76,'Site',color=BLUE,weight='bold');words(f,.68,.58,'Adjusted',color=TEAL,weight='bold');words(f,.71,.32,'• Omit level',fontsize=5.6,color=SLATE)
    words(f,.14,.08,'Spearman ρ   ·   rings −0.3, 0, 0.3, 0.6',fontsize=5.6)
def donor_contrasts(f):
    d=read('Redrawn panels/Figure 4g.tsv');a=axis(f,[.19,.26,.74,.55]);long=[]
    for i,(c,col) in enumerate([('Array',BLUE),('Dissected',TEAL),('DIPPER',PINK)]):
        val=d[c].dropna().sort_values().values
        if not len(val):continue
        ids=np.arange(len(val));a.hlines(i,val.min(),val.max(),lw=1,color='#ACBAC3');low,med,high=np.quantile(val,[.25,.50,.75]);a.hlines(i,low,high,lw=4,color=col,alpha=.48)
        a.scatter(val,i+.16*np.sin(ids*2.39996),s=9,color=col,ec='white',lw=.25,zorder=3);a.scatter(med,i,s=12,marker='D',c=NAVY,zorder=4)
    a.axvline(0,c=SLATE,ls=':',lw=.65);a.set(yticks=[0,1,2],yticklabels=['Array','Dissected','DIPPER'],xlabel='Within-donor CHST3  ·  NP − AF');ink(a)
    words(f,.22,.925,'10 of 33 higher in NP',color=TEAL,weight='bold')
def genotype(f):
    d=read('CHO full matrix');d=d[(d.gag_class=='CS_DS')&d.analyte.isin(['D0a4','D0a6'])].copy()
    tot=read('CHO full matrix').query("gag_class=='CS_DS' and analyte=='Total'").set_index('genotype').value
    m=d.pivot(index='genotype',columns='analyte',values='value').join(tot.rename('total'))
    a=axis(f,[.19,.26,.74,.53]);ink(a)
    show=['WT','B3galt6','Chst3 KI','Chst11/12/13/14'];z=m.reindex(show)
    for i,r in enumerate(z.itertuples()):
        for j,(v,c) in enumerate([(r.D0a4,PINK),(r.D0a6,TEAL)]):
            if not np.isfinite(v) or not np.isfinite(r.total) or r.total<=0:a.scatter(j,i,s=12,marker='x',c='#9AA9B0',lw=.55)
            else:
                a.scatter(j,i,s=5+105*v/r.total,fc=c,ec='white',lw=.35)
        if np.isfinite(r.total):a.text(1.45,i,f'{r.total:.1f}',fontsize=5.6,va='center',color=NAVY)
    a.set(xlim=(-.42,2.3),ylim=(3.55,-.55),xticks=[0,1,1.8],xticklabels=['4S','6S','pmol'],yticks=range(4),yticklabels=['WT','B3galt6','Chst3 KI','4-O KO⁴']);a.tick_params(length=0);a.spines[:].set_visible(False)
    strip=axis(f,[.21,.055,.69,.065],True);all_tot=m.total.dropna();strip.plot(np.log10(1+all_tot),np.zeros(len(all_tot)),'|',color=SLATE,ms=3);strip.set(xlim=(0,max(np.log10(1+all_tot))+.1),ylim=(-1,1))
    words(f,.17,.925,'Product share',weight='bold',color=TEAL);words(f,.19,.145,'× unquantified  ·  rug: all totals',fontsize=5.6,color=SLATE)
    return m.reset_index(),'Four prespecified CHO genotypes compare the shares of mono-4S and mono-6S in the quantified CS/DS pool. Circle area represents product share, crosses mark unquantified products, and the right column reports the class total in pmol. The four-gene knockout removes Chst11, Chst12, Chst13 and Chst14. The source table retains all genotypes.'
def ligands(f):
    d=read('GAG partner map').drop_duplicates(['ligand','gene']);x=d.groupby('ligand').agg(proteins=('gene','size'),median_sites=('NP_sites','median'))
    names={'Chondroitin Sulfate A':'CS-A','Dermatan Sulfate':'DS','Heparan sulfate':'HS','Hyaluronan':'HA','Heparin':'Heparin'}
    for i,(nm,r) in enumerate(x.iterrows()):
        xx=.05+i*.185
        words(f,xx,.78,names[nm],color=NAVY,weight='bold',fontsize=6.1)
        z=d[d.ligand==nm].sort_values('NP_sites');a=axis(f,[xx,.31,.15,.34],True);v=z.NP_sites.fillna(-1).values
        for j,value in enumerate(v):a.scatter(j%10,-(j//10),marker='s',s=9,color='#D2DADF' if value<0 else __import__('matplotlib').colormaps['YlGnBu'](.22+.71*value/6),lw=0)
        a.set(xlim=(-.7,9.7),ylim=(-2.8,.9))
        words(f,xx,.15,f'{int(r.proteins)} proteins',fontsize=5.6)
    return d,'Each square represents one experimentally indexed ligand–protein pair. Ligands retain separate registers. Shade increases with the number of central sites at which the protein was detected (0–6). Counts are catalogue coverage rather than measurements of binding in the disc.'

