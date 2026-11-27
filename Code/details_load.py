from details import *
def screen(a,genes,titleunit='Standardized sample profile'):
    d=t('Rat components').query('eligible==True');m=d[d.gene.isin(genes)].pivot(index='gene',columns='sample',values='log2_median_centered_gene_mean');cols=sorted(m.columns,key=lambda c:('Con' not in c,c));m=m.loc[genes,cols];z=m.sub(m.mean(axis=1),axis=0).div(m.std(axis=1),axis=0);z.columns=['C1','C2','C3','L1','L2','L3']
    heat(a,z,limit=2,label='Within-gene z');a.axvline(2.5,c='white',lw=1.3)
def loading(p):
    a=axis(p,'b');a.text(.02,.98,'200 kPa · 12 h',transform=a.transAxes,va='top',color=R,weight='bold',fontsize=6.25)
    a=axis(p,'d');d=t('Rat enrichment')
    for j,(key,col) in enumerate([('Glycosaminoglycan metabolism',R),('Chondroitin sulfate/dermatan sulfate metabolism',C)]):
        curve=a.lines[j];yy=curve.get_ydata();xx=curve.get_xdata();ix=np.nanargmin(yy);a.scatter(xx[ix],yy[ix],fc=col,ec='white',lw=.45,s=17,zorder=4)
    a=axis(p,'e');m=value(8,'e').delta.sort_values();a.set_xticks(np.arange(len(m)),m.index,rotation=64,ha='right',rotation_mode='anchor',fontsize=5.6)
    a=fresh(p,'f');genes=list(value(8,'f').index);d=t('Rat components');vv=d[d.gene.isin(genes)&d.eligible]
    for i,g in enumerate(genes):
        sub=vv[vv.gene==g]
        for j,(grp,col) in enumerate([('Control',B),('Pressure',R)]):
            y=sub[sub.group==grp].log2_median_centered_gene_mean.to_numpy();xp=i+(j-.5)*.36
            a.scatter(xp+np.linspace(-.065,.065,len(y)),y,c=col,s=14,ec='white',lw=.33,label=grp if i==0 else None,zorder=3);a.hlines(y.mean(),xp-.11,xp+.11,color=col,lw=1)
    a.set_xticks(range(len(genes)),genes,rotation=25,ha='right');a.set_ylabel('Centred log2 LFQ');minileg(a,ncol=1,loc='lower center',bbox_to_anchor=(.55,1),fontsize=5.25)
    a=fresh(p,'h');genes=list(value(8,'h').index);screen(a,genes);a.tick_params(axis='y',labelsize=5.55);a.tick_params(axis='x',labelrotation=0)
    a=fresh(p,'i');d=value(8,'i');m=d.sort_values('NES');labs={'CS-GAG biosynthesis':'CS synthesis','Degradation of the extracellular matrix':'ECM degradation','Extracellular matrix organization':'ECM organization'}
    for i,(name,rr) in enumerate(m.iterrows()):a.hlines(i,0,rr.NES,lw=1.35,color=C if rr.NES<0 else R);a.scatter(rr.NES,i,s=10+rr['size']*.14,c=C if rr.NES<0 else R,ec='white',lw=.3,zorder=3)
    a.set_yticks(range(len(m)),[labs.get(x,x)for x in m.index],fontsize=5.45);ref(a);a.set_xlabel('NES · size = pathway members')
    a=fresh(p,'j');d=value(8,'j')
    for i,(g,v) in enumerate(d.groupby('gene',sort=True)):
        yy=v.fixed_offset_median_difference;xx=v.raw_median_difference
        a.vlines(i,yy.min(),yy.max(),color=PAL[i%6],lw=.9,alpha=.55);x=i+np.linspace(-.17,.17,len(yy))
        a.scatter(x,yy,c=PAL[i%6],s=11,ec='white',lw=.2,zorder=3);a.plot([i-.19,i+.18],[yy.median()]*2,color=INK,lw=1)
    labs=sorted(d.gene.unique());a.set_xticks(range(len(labs)),labs,rotation=62,ha='right',rotation_mode='anchor',fontsize=5.5);a.set_ylabel('Peptide log2 change');ref(a,False)
    a=fresh(p,'l');d=value(8,'l').iloc[:,0].sort_values();cols=[C if v<0 else R for v in d];a.barh(range(len(d)),d,color=cols,height=.61);a.set_yticks(range(len(d)),d.index);ref(a);a.set_xlabel('Load − control (log2)')
def ring(p):
    f=fresh(p,'a',True);a=f.add_axes([.015,.085,.87,.805]);a.set(xlim=(-1.44,1.63),ylim=(-1.28,1.28),aspect='equal');a.axis('off')
    ligs=['Chondroitin Sulfate A','Dermatan Sulfate','Heparan sulfate'];short=['CS-A','DS','HS'];cols=[R,Y,C];src=t('GAG partner map');q=src[src.ligand.isin(ligs)];data=q.groupby(['ligand','gene']).interaction_type.apply(lambda s:'direct interaction'in set(s));names=sorted(q.gene.unique(),key=lambda k:(-len(q[q.gene==k].ligand.unique()),k));lookup=q.drop_duplicates('gene').set_index('gene')
    dr=np.pi/180
    def arc(lo,hi,ri,ro,col,hatch=None):a.add_patch(Wedge((0,0),ro,lo,hi,width=ro-ri,fc=col,ec='white'if not hatch else'#99A5A8',lw=.6,hatch=hatch))
    source={};left=104
    for j,(li,co) in enumerate(zip(ligs,cols)):
        ns=[g for g in names if (li,g)in data.index];extent=137*len(ns)/22
        arc(left,left+extent,.82,.98,co)
        mid=dr*(left+extent/2);a.text(1.045*np.cos(mid),1.045*np.sin(mid),short[j],ha='right',va='center',color=co,weight='bold',fontsize=8)
        for n,th in zip(ns,np.linspace(left+2,left+extent-2,len(ns))):source[(li,n)]=th*dr
        left+=extent+5
    centers=dict(zip(names,np.linspace(84,-92,len(names))));norm=Normalize(-4,4)
    for k,theta in centers.items():
        co=lookup.loc[k];arc(theta-5.8,theta+5.8,.82,.90,'#6C8391')
        for ix,field in enumerate(['young_NP_minus_OAF','older_NP_minus_OAF']):
            val=co[field];arc(theta-5.8,theta+5.8,.909+ix*.09,.995+ix*.09,DIV(norm(val)) if np.isfinite(val)else'#E4E7E7',None if np.isfinite(val)else'////')
        tt=theta*dr;xp,yp=1.13*np.cos(tt),1.13*np.sin(tt)
        # Top/bottom ends are offset radially to retain each distinct protein label.
        printed=(str(names.index(k)+1)+' '+k) if k in names[:4] else k
        a.text(xp+.010,yp,printed,ha='left' if xp>=-.1 else 'center',va='center',fontsize=6.15,weight='bold' if k in names[:4] else 'normal')
    for (li,g),direct in data.items():
        t1=source[li,g];t2=(centers[g]+(ligs.index(li)-1)*2.2)*dr
        pt=lambda rad,th:(rad*np.cos(th),rad*np.sin(th))
        path=Curve([pt(.82,t1),pt(.32,t1),pt(.30,t2),pt(.82,t2)],[1,4,4,4])
        a.add_patch(PathPatch(path,fc='none',ec=cols[ligs.index(li)],ls='-' if direct else(0,(2.3,1.5)),lw=1.13,alpha=.86))
    assert len(data)==22
    f.text(.035,.86,'22 recorded pairs',fontsize=6.7,color=INK,weight='bold')
    f.text(.79,.82,'NP − outer AF',fontsize=6.0,color=INK,weight='bold');f.text(.79,.765,'Inner: 16 y\nOuter: 59 y',va='top',fontsize=5.95,color=G)
    shared=[n for n in names if all((l,n) in data.index for l in ligs)]
    mini=f.add_axes([.807,.315,.158,.262]);values=lookup.loc[shared,['young_NP_minus_OAF','older_NP_minus_OAF']]
    mini.imshow(values,aspect='auto',vmin=-4,vmax=4,cmap=DIV.with_extremes(bad='#DDE2E4'));clean(mini)
    assert shared==names[:4]
    mini.set_yticks(range(len(shared)),['1','2','3','4'],fontsize=5.6);mini.set_xticks([0,1],['16 y','59 y'],fontsize=5.6)
    mini.tick_params(length=0,pad=.4);f.text(.807,.599,'All 3 ligands',fontsize=5.9,color=INK)
    cb=f.colorbar(mpl.cm.ScalarMappable(norm=norm,cmap=DIV),cax=f.add_axes([.73,.13,.22,.018]),orientation='horizontal',ticks=[-4,0,4]);cb.ax.tick_params(labelsize=5.6,pad=.4,length=1)
    f.text(.033,.021,'Solid: direct binding     Dashed: other experimental     Hatched: unavailable',fontsize=5.8,color=G)
def ecology(p):
    ring(p);a=axis(p,'b');im=a.images[0];arr=im.get_array()
    for i in range(arr.shape[0]):
        for j in range(arr.shape[1]):
            if i!=j and arr[i,j]>=.15:a.text(j,i,f'{arr[i,j]:.2f}',ha='center',va='center',fontsize=5.65,color='white'if arr[i,j]>.59 else INK)
    a=fresh(p,'c');m=value(9,'c');y=np.arange(len(m))
    for i,(_,rr) in enumerate(m.iterrows()):
        if rr.notna().all():a.plot(rr.to_numpy(),[i-.12,i+.12],color='#B3C2C5',lw=1.0)
    a.scatter(m['16 y'],y-.12,c=B,s=14,label='16 y');a.scatter(m['59 y'],y+.12,c=R,marker='D',s=13,label='59 y');ref(a);a.set(yticks=y,yticklabels=m.index,xlabel='NP − outer AF (log2)');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.55,1),fontsize=5.35)
    a=fresh(p,'d');d=value(9,'d');ot=d['other experimental']+d['physical association'];a.bar(range(len(d)),d['direct interaction'],color=C,width=.66,label='Direct');a.bar(range(len(d)),ot,bottom=d['direct interaction'],color='#B7CBD4',width=.66,label='Other');a.set(xticks=range(len(d)),xticklabels=d.index,ylabel='Ligand–protein pairs');minileg(a,ncol=2,loc='upper left',fontsize=5.4)
    a=fresh(p,'g');m=value(9,'g');ix=np.arange(4);labs=['HA','CS-A','CS-C','Chn']
    for i,lab in enumerate(labs):
        q=m[m.substrate==lab].set_index('enzyme');a.hlines(i,q.at['SPAM1','efficiency'],q.at['HYAL1','efficiency'],color='#A7B6B7',lw=1.2)
        for en,co,mk in [('HYAL1',B,'o'),('SPAM1',R,'D')]:
            v=q.at[en,'efficiency'];a.scatter(v,i,c=co,marker=mk,s=20,ec='white',lw=.4,label=en if i==0 else None,zorder=3)
    a.set(yscale='linear',xscale='log',yticks=ix,yticklabels=labs,xlabel='Vmax / Km · pH 4.0');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=5.6);a.invert_yaxis()
    a=fresh(p,'h');v=value(9,'h').iloc[:,0];a.barh(range(4),v,color=[G,R,C,Y],height=.56);ref(a,True,1);a.set(yticks=range(4),yticklabels=v.index,xlabel='Rate / HA',xlim=(0,2.47));a.invert_yaxis()
    for i,z in enumerate(v):a.text(z+.045,i,f'{z:.1f}',va='center',fontsize=6.2,color=INK)
    a=fresh(p,'i');m=value(9,'i').dropna(subset=['rho']).sort_values('rho');effect_rows(a,m.rho,[f'{k} ({int(n)})'for k,n in m.paired_sites.items()],col=[C if v<0 else R for v in m.rho],unit='Site ρ · n in brackets')
    a=fresh(p,'k');d=value(9,'k').dropna(subset=['relative']);zs=['OAF','IAF','NP/IAF','NP']
    for j,(dn,col,mk) in enumerate([('young',B,'o'),('aged',R,'D')]):
        med=[];off=(-.09,.09)[j]
        for i,key in enumerate(zs):
            v=d[(d.zone==key)&(d.donor==dn)].relative.to_numpy();med.append(np.median(v)if len(v)else np.nan);a.scatter(i+off+np.linspace(-.06,.06,len(v)),v,c=col,marker=mk,s=10,alpha=.55,lw=.25,ec='white')
        a.plot(np.arange(4)+off,med,marker=mk,ms=3,ls='-' if j==0 else '--',lw=1.15,c=col,label='16 y'if j==0 else'59 y')
    a.set(xticks=range(4),xticklabels=zs,ylabel='Relative log2 LFQ');minileg(a,ncol=2,loc='upper left',fontsize=5.5)

