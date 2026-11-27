"""Panel-specific analytical encodings for the final print layout."""
from studio import *
from matplotlib import transforms
from matplotlib.patches import FancyArrowPatch, Arc, Polygon, Wedge, PathPatch
from matplotlib.path import Path as Curve
from scipy.stats import gaussian_kde
from scipy.ndimage import gaussian_filter
from matplotlib.font_manager import FontProperties
def value(n,k):
    path=SRC/('Population panel values' if n<3 else 'Panel values')/f'Figure {n}{k}.tsv'
    return pd.read_csv(path,sep='\t',index_col=0)
def fresh(p,k,custom=False):
    plt.close(p.tiles.pop(k)[0])
    return p.custom(k) if custom else p.axis(k)
def countlabel(n):return f'{n:.0f}' if abs(n)>=100 else f'{n:.1f}'
def rug(a,v,side='x',color=C):
    v=np.asarray(v);v=v[np.isfinite(v)]
    if side=='x':a.vlines(v,.01,.065,transform=a.get_xaxis_transform(),color=color,lw=.35,alpha=.38)
    else:a.hlines(v,.01,.055,transform=a.get_yaxis_transform(),color=color,lw=.35,alpha=.38)
def points_hist(a,values,col,xname):
    q=pd.Series(values).dropna();nroute=19
    a.hist(q,bins=nroute,fc=col,edgecolor='white',lw=.42,alpha=.84)
    mid=q.median();a.axvline(mid,c=INK,ls='--',lw=.8);rug(a,q,color=INK)
    a.text(.98,.97,f'Median {mid:.2f}',ha='right',va='top',transform=a.transAxes,fontsize=6.3,color=INK)
    a.set(xlabel=xname,ylabel='Countries')
def quant_rain(a,groups,ylab,colors=None):
    colors=colors or PAL
    for i,(key,arr) in enumerate(groups.items()):
        v=np.sort(pd.Series(arr).dropna().to_numpy(float))
        if not len(v):continue
        col=colors[i%len(colors)]
        if len(v)>=6 and np.ptp(v)>0:
            yy=np.linspace(v.min(),v.max(),110);dens=gaussian_kde(v)(yy);a.fill_betweenx(yy,i-.04-.28*dens/dens.max(),i-.04,fc=col,alpha=.36,lw=.25,edgecolor=col)
        a.scatter(i+.055+np.linspace(0,.17,len(v)),v,s=10,fc=col,ec='white',lw=.28,zorder=3)
        a.plot([i-.18,i+.04],[np.median(v)]*2,c=INK,lw=1.3,zorder=4)
    a.axhline(0,c=G,ls=':',lw=.5);a.set_xticks(range(len(groups)),list(groups));a.set_ylabel(ylab);a.margins(x=.10)
def effect_rows(a,vals,names,col=C,unit='',ref_=0,fmt='.2f'):
    vals=np.asarray(vals,float);inds=np.arange(len(vals));vlim=max(np.nanmax(np.abs(vals-ref_)),.01)
    for i,(n,v) in enumerate(zip(names,vals)):
        if not np.isfinite(v):continue
        tone=col if isinstance(col,str)else col[i];a.hlines(i,ref_,v,color=tone,lw=2.1,alpha=.65);a.scatter(v,i,s=19,c=tone,ec='white',lw=.35,zorder=3)
        a.annotate(format(v,fmt),(v,i),xytext=(3 if v>=ref_ else -3,0),textcoords='offset points',ha='left' if v>=ref_ else 'right',va='center',fontsize=5.95,color=tone,weight='bold')
    a.axvline(ref_,color=G,lw=.55,ls=':');a.set_yticks(inds,names);a.invert_yaxis();a.set_xlabel(unit);a.margins(x=.33,y=.17)
def axis(p,k):return p.tiles[k][0].axes[0]
def population(p):
    from population import country,age
    n=p.n
    if n==1:
        # The national scatter and map share their data attribute and colour scale.
        a=fresh(p,'c');v=country();x=v.count_millions_2023;y=v.r2023/1000
        a.scatter(x,y,c=y,cmap=LinearSegmentedColormap.from_list('national',['#E6CB81','#D96E58','#602D67']),s=8,lw=.2,ec='white',alpha=.85)
        a.set(xscale='log',xlabel='Cases (millions)',ylabel='Rate (10³ / 100,000)')
        for who,offs in [('China',(.65,.075)),('India',(.71,.48))]:
            if who in v.index:
                a.annotate(who,(x[who],y[who]),xytext=offs,textcoords='axes fraction',ha='left',fontsize=6.1,color=INK,bbox={'fc':'white','ec':'none','alpha':.8,'pad':.15},arrowprops={'arrowstyle':'-','lw':.5,'color':G})
        a=axis(p,'f')
        for obj in list(a.texts):
            if obj.get_text()=='Age-specific rate':obj.remove()
        a=axis(p,'g');a.get_legend().remove();a.text(.84,.24,'Male',transform=a.transAxes,color=B,fontsize=6.3,weight='bold');a.text(.82,.61,'Female',transform=a.transAxes,color=R,fontsize=6.3,weight='bold')
        a=fresh(p,'h');points_hist(a,value(1,'h').iloc[:,0],P,'Female / male rate')
        a=fresh(p,'j');v=value(1,'j').iloc[:,0].dropna().sort_values();a.step(v,100*(np.arange(len(v))+1)/len(v),where='post',c=Y,lw=1.5);rug(a,v,color=Y)
        a.hlines(50,v.min(),v.median(),color=G,ls=':',lw=.7);a.scatter(v.median(),50,c=Y,ec=INK,lw=.3,s=16)
        a.set(xlabel='DALYs / prevalent case',ylabel='Cumulative (%)',ylim=(-2,103));a.text(.04,.92,f'Median {v.median():.3f}',transform=a.transAxes,fontsize=6.3,color=INK)
        a=axis(p,'l');d=value(1,'l')
        for i,(k,rr) in enumerate(d.iterrows()):
            val=rr.count_millions_2023;a.annotate(f'{val:.0f} M',(val,k),xytext=(0,4),textcoords='offset points',ha='center',fontsize=6.2,color=C)
        a=axis(p,'e');m=value(1,'e')
        for i,(_,row) in enumerate(m.iterrows()):a.scatter(row.r2023,i,c=PAL[i],s=18,zorder=4,ec='white',lw=.32)
        a=axis(p,'k');a.images[0].set_cmap(LinearSegmentedColormap.from_list('age_ratio',['#F6EBC6','#91C9A6','#2999A2','#25477D']))
    else:
        a=axis(p,'c');xl=a.get_xlim();yl=a.get_ylim()
        a.fill_between([0,xl[1]],yl[0],0,color=C,alpha=.045,zorder=-4);a.set_xlim(xl);a.set_ylim(yl)
        for tx in a.texts:
            if tx.get_text()=='165 / 204':tx.set_text('165 / 204\ncount ↑, rate ↓');tx.set_fontsize(6.4)
        a=fresh(p,'e');v=value(2,'e').iloc[:,0];points_hist(a,v,B,'2023 rank − 1990 rank')
        a=axis(p,'f');z=value(2,'f').iloc[:,0]
        for bar,(age_,v) in zip(a.patches,z.items()):
            bar.set_facecolor(R if v==z.max() else C);bar.set_alpha(.88)
        a.text(.97,.98,'Peak contribution\n'+str(int(z.idxmax()))+'–'+str(int(z.idxmax()+4))+' y',transform=a.transAxes,ha='right',va='top',fontsize=6.1,color=R,weight='bold')
        a=axis(p,'h');x=value(2,'h');a.fill_between(range(5),x.n_relative_change_pct,x.r_relative_change_pct,color='#B9D7D5',alpha=.35,zorder=-2)
        a=axis(p,'i');v=value(2,'i');rug(a,v.Male,color=P);rug(a,v.Female,side='y',color=P)
        a=axis(p,'l');v=value(2,'l');a.fill_between(v.index.to_numpy(float),v.iloc[:,0],v.iloc[:,1],fc=R,alpha=.12,lw=0)
        a=axis(p,'b');d=value(2,'b')
        for i,(k,v) in enumerate(d.iterrows()):a.annotate(f'{v.change:+.1f}%',(v.change,k),xytext=(-2,-7 if i==0 else 6),textcoords='offset points',ha='right',fontsize=6.25,color=R,weight='bold')
def genetics(p):
    # A second annotation track places credible-set location and certainty on the same genome coordinate as the association.
    a=axis(p,'a');fg=t('FG members');length=[248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,58617616,64444167,46709983,50818468,156040895];offset=np.r_[0,np.cumsum(length)]
    rep=fg.loc[fg.groupby('source_cs_id').cs_specific_prob.idxmax()];xx=[(offset[int(r.chrom_num)-1]+r.position)/1e8 for r in rep.itertuples()]
    a.vlines(xx,-2.6,-.65,colors=SEQ(rep.cs_specific_prob.to_numpy()),lw=1.0);a.set_ylim(-2.8,28);a.text(.015,.068,'Fine-mapped sets',transform=a.transAxes,fontsize=5.55,color=G,bbox={'fc':'white','ec':'none','pad':.15});a.set_yticks([0,10,20])
    a=axis(p,'b');m=t('MVP aligned loci').query("QC_status=='PASS'");rug(a,m.FinnGen_beta_ALT,color=B)
    a=axis(p,'c');leg=a.get_legend()
    if leg:leg.set_title('FIN r²',prop={'size':5.7})
    a=fresh(p,'e');ordr=['synovium','low_grade','high_grade','fat_pad'];prob=t('Primary H4').set_index('tissue').loc[ordr];sens=t('Joint QTL priors')
    base=np.zeros(4);assert np.allclose(prob[['H0','H1','H2','H3','H4']].sum(axis=1),1)
    for h,col in [('H4',C),('H3',Y),('H1',B),('H2',P),('H0','#CDD5D7')]:
        a.barh(np.arange(4),prob[h],height=.46,left=base,color=col,label=h);base+=prob[h].to_numpy()
    for i,kind in enumerate(ordr):
        val=sens[sens.tissue==kind].H4;a.hlines(i+.29,val.min(),val.max(),color=INK,lw=.75);a.scatter(prob.loc[kind,'H4'],i+.29,s=7,marker='D',c=INK)
    a.set(yticks=range(4),yticklabels=['Synovium','Cartilage · low','Cartilage · high','Fat pad'],ylim=(3.65,-.48),xlim=(-.025,1.01),xlabel='Colocalization posterior');minileg(a,ncol=5,loc='lower center',bbox_to_anchor=(.53,1),fontsize=5.4)
    f=fresh(p,'f',True);a=f.add_axes([.025,.12,.94,.72]);a.set(xlim=(0,10),ylim=(0,3));a.axis('off')
    for i,(base_,color) in enumerate([('C',B),('A',R)]):
        yy=2.15-i*.84;a.plot([.6,6.9],[yy,yy],c=G,lw=.75)
        for xx in [.8,2.3,3.6]:a.add_patch(Rectangle((xx,yy-.095),.65,.19,fc=B,ec='none'))
        a.add_patch(Rectangle((4.65,yy-.12),2.05,.24,fc='#D9E6E8',ec='none'))
        a.scatter(5.8,yy,c=color,marker='D',s=29,ec='white',lw=.5,zorder=3);a.text(6.99,yy,base_,ha='left',va='center',color=color,fontsize=8.1,weight='bold')
    a.text(.47,2.67,'rs4148941 · 3′ UTR',fontsize=6.3,color=INK)
    a.text(.48,.40,'Human NP RNA',fontsize=6.05);a.text(5,.38,'A < C',fontsize=8.2,weight='bold',color=R);a.text(5,-.10,'P = 0.008',fontsize=5.9)
    a=fresh(p,'g');a.barh([0,1],[1,.73],height=.46,color=[B,R]);a.set(yticks=[0,1],yticklabels=['C','A'],xlim=(0,1.20),ylim=(-.55,1.7),xlabel='Reporter activity (C = 1)')
    for yy,v in [(0,1),(1,.73)]:a.text(v+.02,yy,f'{v:.2f}',va='center',fontsize=6.3,weight='bold',color=INK)
    a.text(.02,.98,'C28/I2 · miR-513a-5p',transform=a.transAxes,va='top',fontsize=5.9,color=G)
    a=fresh(p,'h');m=fg.sort_values(['source_cs_id','cs_specific_prob'],ascending=[True,False]);vec=[]
    for k,g in m.groupby('source_cs_id'):
        pp=g.cs_specific_prob.to_numpy();vec.append([k,len(g),pp[0],sum(pp[1:5]),sum(pp[5:])])
    v=pd.DataFrame(vec,columns=['component','size','lead','next4','other']).sort_values('lead',ascending=False)
    base=np.zeros(len(v))
    for key,col in [('lead',B),('next4',C),('other',Y)]:a.bar(np.arange(len(v)),v[key],bottom=base,width=.89,color=col,label={'lead':'Lead','next4':'Ranks 2–5','other':'Other'}[key]);base+=v[key].to_numpy()
    a.set(xlim=(-1,len(v)),ylim=(0,1.06),xlabel='48 sets ordered by lead PIP',ylabel='Posterior mass',yticks=[0,.5,1]);minileg(a,ncol=3,loc='lower center',bbox_to_anchor=(.52,1),fontsize=5.45)
    a=fresh(p,'i');v=value(3,'i').iloc[:,0].sort_values();a.barh(v.index,v,color=[P,Y,'#66AFBA',C,B],height=.58)
    for j,w in enumerate(v):a.text(w+.2,j,f'{w:.1f}',va='center',fontsize=5.8,color=INK)
    a.set_xlabel('Sum of member PIPs');a.set_xlim(0,v.max()*1.16)
    a=fresh(p,'k');d=value(3,'k').iloc[:,0];a.hlines(range(2),d,1,color=[C,Y],lw=2);a.scatter(d,range(2),s=25,c=[C,Y],ec='white',lw=.4,zorder=3);ref(a,True,1)
    for j,v in enumerate(d):a.annotate(f'{v:.3f}',(v,j),xytext=(0,5),textcoords='offset points',ha='center',weight='bold',fontsize=6.7)
    a.set(yticks=[0,1],yticklabels=['Disc disorder','Dorsalgia'],xlim=(.89,1.01),ylim=(-.35,1.48),xlabel='Odds ratio · rs1871452-T')
    a=fresh(p,'l');v=value(3,'l');q=v.div(v.sum(axis=0),axis=1)*100
    a.barh([0,1],q.loc['Outside'],color='#B6C2C7',height=.5);a.barh([0,1],q.loc['Inside'],left=q.loc['Outside'],color=C,height=.5)
    for j,frac in enumerate(q.loc['Inside']):a.text(1,j,f'{frac:.1f}% in peak',fontsize=6.25,va='center',color=INK,weight='bold')
    a.set(yticks=[0,1],yticklabels=['Members','PIP mass'],xlim=(0,100),xlabel='Within each total (%)',ylim=(-.55,1.55))
def cells(p):
    from donor_matrix import draw
    draw(p)
    a=axis(p,'c');a.text(.02,.05,'2,670 double-positive cells',transform=a.transAxes,color='#8B441C',fontsize=6.25,weight='bold',bbox=dict(fc='white',ec='none',alpha=.82,pad=.2))
    f=fresh(p,'e',True);a=f.add_axes([.19,.23,.49,.65]);d=t('Human donor correlations').query("endpoint=='ACAN'").set_index('cohort');co=['GSE165722','GSE153066','GSE244889','GSE230809']
    vals=[];a.axhspan(3.58,4.42,fc='#F9E7E7',zorder=-2)
    for i,key in enumerate(co):
        z=d.loc[key];lo,hi=np.tanh(np.arctanh(z.spearman_r)+np.array([-1,1])*1.96/np.sqrt(z.n_donors-3));vals.append((int(z.n_donors),z.spearman_r,lo,hi));a.hlines(i,lo,hi,color=B,lw=1.2);a.scatter(z.spearman_r,i,c=C,marker='s',s=12+z.n_donors*.50,zorder=3)
    pooled=t('Rank correlation sensitivity').query("gene=='CHST3' and endpoint=='ACAN'").iloc[0];lo,v,hi=pooled.pointwise_lo,pooled.rho,pooled.pointwise_hi
    a.fill([lo,v,hi,v],[4,3.67,4,4.33],color=R);vals.append((None,v,lo,hi));ref(a)
    a.set(yticks=range(5),yticklabels=co+['Pooled'],ylim=(4.48,-.52),xticks=[-1,0,1],xlim=(-1.05,1.05));a.set_xlabel('CHST3–ACAN rank correlation',fontsize=6.1,labelpad=.3);a.tick_params(labelsize=5.7)
    f.text(.727,.90,'n',ha='center',weight='bold',fontsize=5.8);f.text(.795,.90,'ρ [95% interval]',weight='bold',fontsize=5.8)
    for i,(n,v,lo,hi) in enumerate(vals):
        yy=.23+.65*(4.48-i)/5
        f.text(.727,yy,'—' if n is None else str(n),va='center',ha='center',fontsize=5.7)
        f.text(.78,yy,f'{v:.2f} [{lo:.2f}, {hi:.2f}]',va='center',fontsize=5.75,color=R if n is None else INK)
    a=axis(p,'f');d=t('Workbook RNA donor inputs')
    for co,col in [('GSE153066',B),('GSE70362',R)]:
        q=d.query('source==@co').pivot(index='donor',columns='gene',values='expression')[['CHST3','ACAN']].dropna().rank(pct=True);rug(a,q.CHST3,color=col)
    a=fresh(p,'g');d=value(4,'g');quant_rain(a,{k:d[k] for k in d},'NP − AF (log scale)',[C,R,Y])
    a=fresh(p,'h');m=value(4,'h');ix=np.arange(len(m))
    for i,(_,v) in enumerate(m.iterrows()):a.hlines(i,v.min(),v.max(),color='#A7B9BA',lw=1.05)
    a.scatter(m.iloc[:,0],ix,s=14,c=B,marker='o',label='153066');a.scatter(m.iloc[:,1],ix,s=15,c=R,marker='D',label='230809');ref(a);a.set_yticks(ix,['CS/DS synth.','GAG degrad.','HS synth.','Linker','Sulfation'] if list(m.index)==sorted(m.index) else m.index);a.set_xlabel('Disease − control');minileg(a,ncol=2,loc='lower center',bbox_to_anchor=(.5,1),fontsize=5.5)
    a=fresh(p,'i');d=value(4,'i');cols=['PAPSS1','PAPSS2','B3GAT3','ACAN'];quant_rain(a,{k:d[k] for k in cols},'Paired NP − AF', [C,B,Y,R]);a.tick_params(axis='x',labelrotation=46,labelsize=5.7)
    a=fresh(p,'k');m=value(4,'k').sort_values('ratio');y=np.arange(len(m));a.hlines(y,1,m.ratio,color='#86C1BA',lw=1.2);a.scatter(m.ratio,y,s=8+35*m.cells/m.cells.max(),c=C,ec='white',lw=.4,zorder=3);ref(a,True,1);a.set(yticks=[0,5,10],yticklabels=['1','6','11'],xlabel='Observed / expected',ylabel='Donor rank');a.text(.96,.08,'Size: NP cells',transform=a.transAxes,ha='right',fontsize=5.75,color=G)

