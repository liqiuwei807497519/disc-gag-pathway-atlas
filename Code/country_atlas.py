from atlas_ink import *
from population import D,country
from epicenter import palette
from matplotlib.colors import ListedColormap,SymLogNorm
def geographic_register(p):
    f=p.tiles['a'][0];axes=list(f.axes)
    assert len(axes)==5
    # Keep the equal-area geography and the three projected-region bindings from the original rendering.
    axes[0].set_position([.008,.388,.984,.606])
    for j,a in enumerate(axes[1:4]):a.set_position([.018+j*.329,.222,.31,.15])
    axes[4].set_position([.235,.175,.55,.017])
    for txt in f.texts:
        if 'Age-standardized prevalence' in txt.get_text():txt.set_position((.51,.133));txt.set_fontsize(5.6)
    q=country().sort_values(['n2023'],ascending=False,kind='stable');cm,norm,_=palette(1)
    rail=f.add_axes([.105,.042,.84,.050]);mat=np.stack([q.r1990,q.r2023]);mesh(rail,mat,cmap=cm,norm=norm);rail.set_yticks([0,1],['1990','2023'],fontsize=5.55)
    rail.add_patch(Rectangle((-.5,-.5),10,2,fill=False,ec=HOT,lw=.95))
    f.text(.11,.007,'204 locations · descending 2023 caseload',fontsize=5.65,color=INKBLUE)
    save('1a country rate register',q[['r1990','r2023','n2023']])
def national(p):
    f=fresh(p,'c',True)
    d=D[(D.table_kind=='country')&D.metric.isin(['Prevalence','DALY'])].copy()
    assert len(d)==204*2*3 and not d.duplicated(['location','metric','sex']).any()
    anchor=d.query("metric=='Prevalence' and sex=='Both'").set_index('location').copy()
    x=anchor.n_relative_change_pct;y=anchor.r_relative_change_pct
    anchor['class']=np.select([(x>0)&(y<0),(x>0)&(y>0),(x<0)&(y<0)],[0,1,2],default=3)
    anchor=anchor.sort_values(['class','r_relative_change_pct','location']);order=anchor.index
    ns=anchor.groupby('class').size().to_dict();assert ns=={0:165,1:31,2:8}
    arr=[];names=[]
    for metric,field,unit in [('Prevalence','n_relative_change_pct','Cases'),('Prevalence','r_relative_change_pct','Std. prevalence'),('DALY','n_relative_change_pct','DALYs'),('DALY','r_relative_change_pct','Std. DALY rate')]:
        for sex in ['Both','Female','Male']:
            row=d[(d.metric==metric)&(d.sex==sex)].set_index('location')[field].reindex(order).replace([np.inf,-np.inf],np.nan)
            arr.append(row.to_numpy());names.append(unit+' | '+sex)
    matrix=pd.DataFrame(np.asarray(arr),index=names,columns=order)
    save('2c country contrast atlas',matrix)
    save('2c country order',anchor[['n_relative_change_pct','r_relative_change_pct','class']].assign(atlas_column=np.arange(1,205)))
    bands=[-np.inf,-50,-20,-5,0,5,20,50,100,200,np.inf]
    cols=['#253A77','#326DA3','#56AABB','#AED9CF','#F3EFCC','#F5D48B','#F0AE6C','#E87B62','#D64F64','#9F255E']
    # Classify exact zeros separately rather than assigning a positive direction.
    vals=matrix.to_numpy();ids=np.searchsorted(bands[1:-1],vals,side='right').astype(float);ids[vals==0]=10;ids[~np.isfinite(vals)]=np.nan
    ax=f.add_axes([.215,.477,.75,.348]);mesh(ax,ids,vmin=-.5,vmax=10.5,cmap=ListedColormap(cols+['#FCFBF7']))
    for i in [2.5,5.5,8.5]:ax.axhline(i,c='white',lw=1.05)
    for ix in [164.5,195.5]:ax.axvline(ix,c=INKBLUE,lw=.65)
    ax.set_yticks(range(12),['B','F','M']*4,fontsize=5.65)
    for j,lab in enumerate(['Cases','Std. prev.','DALYs','Std. DALYs']):
        f.text(.155,.477+.348*(1-(j*3+1.5)/12),lab,ha='right',va='center',color=INKBLUE,fontsize=6.25)
    bar=f.add_axes([.215,.837,.75,.035]);bar.set(xlim=(-.5,203.5),ylim=(0,1));bar.axis('off')
    start=-.5
    for qty,tone in [(165,OCEAN),(31,HOT),(8,'#6F7B99')]:
        bar.add_patch(Rectangle((start,0),qty,.9,fc=tone,ec='white',lw=.4))
        bar.text(start+qty/2,.43,str(qty),va='center',ha='center',color='white',weight='bold',fontsize=6);start+=qty
    f.text(.063,.902,'165 / 204',fontsize=14.3,color=OCEAN,weight='bold',va='bottom')
    f.text(.33,.917,'more cases, lower age-standardized prevalence',fontsize=6.95,weight='bold',color=INKBLUE)
    f.text(.04,.421,'B both · F female\nM male',va='top',fontsize=5.6,color=G)
    # One shared, labelled ordinal key for all twelve tracks.
    ka=f.add_axes([.345,.426,.53,.023]);ka.imshow(np.arange(10)[None,:],cmap=ListedColormap(cols),vmin=0,vmax=9,aspect='auto',interpolation='nearest');ka.set(xticks=np.arange(9)+.5,xticklabels=['−50','−20','−5','0','5','20','50','100','200'],yticks=[]);ka.tick_params(labelsize=5.6,length=.5,pad=.3);ka.spines[:].set_visible(False)
    f.text(.305,.440,'Change (%)',fontsize=5.8,ha='right',va='center')
    a=f.add_axes([.135,.108,.70,.235]);a.set_xscale('symlog',linthresh=25)
    for group,col in [(0,OCEAN),(1,HOT),(2,'#6F7B99')]:
        z=anchor[anchor['class']==group];a.scatter(z.n_relative_change_pct,z.r_relative_change_pct,c=col,s=9,edgecolors='white',linewidths=.24,alpha=.85)
    a.axhline(0,c=G,lw=.5);a.axvline(0,c=G,lw=.5)
    a.set(xlabel='Change in prevalent cases (%)',ylabel='Std. rate Δ (%)')
    a.tick_params(labelsize=5.75)
    f.text(.86,.268,'Cases / rate',weight='bold',fontsize=5.6,color=INKBLUE)
    for j,(tag,col) in enumerate([('↑ / ↓',OCEAN),('↑ / ↑',HOT),('↓ / ↓','#6F7B99')]):f.text(.875,.21-j*.054,tag,fontsize=6.35,weight='bold',color=col)

