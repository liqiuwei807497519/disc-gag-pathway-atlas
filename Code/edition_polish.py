"""Polish native plotting artists at their printed panel size."""
import numpy as np
from matplotlib.patches import Rectangle
from matplotlib import patheffects
from matplotlib.ticker import FixedLocator,ScalarFormatter,NullLocator
from matplotlib.text import Annotation
from studio import INK,PROOF
from edition_panels import TEAL,PINK,BLUE,GREY,LIGHT,read
import json
def render(p):
    out={}
    for key,(fig,_) in p.tiles.items():
        tag=str(p.n)+p.letters[key]
        if not fig.axes:continue
        axes=sorted(fig.axes,key=lambda a:a.get_position().width*a.get_position().height,reverse=True)
        a=axes[0]
        ts=[t for ax in fig.axes for t in ax.texts]+list(fig.texts)
        out[tag]={'axes':[(x.get_xlabel(),x.get_ylabel(),[y.get_text() for y in x.get_yticklabels()][:12]) for x in axes],'text':[z.get_text() for z in ts]}
        from edition_detail import extra
        extra(tag,fig,a,axes,ts)
        def mark(ax,s,x=.98,y=.90,ha='right'):
            ax.text(x,y,s,transform=ax.transAxes,ha=ha,va='top',fontsize=5.8,weight='bold',color=INK,zorder=12,bbox=dict(boxstyle='round,pad=.14',fc='white',alpha=.93,ec='none'))
        if tag in ['1k','1l','2j','2k']:
            if a.get_xlim()[1]>85:a.axvspan(50,90,facecolor=PINK,alpha=.045,zorder=-4)
        if tag=='1g':a.axvline(1,c=GREY,lw=.65,ls=':')
        if tag=='2a':
            for bx in fig.axes:
                pos=bx.get_position()
                if pos.width>.48 and pos.height<.065:
                    bx.set_position([.39,.078,.56,.025]);bx.tick_params(axis='x',pad=.7)
            for tx in ts:
                if 'standardized prevalence (%)' in tx.get_text().lower():
                    tx.set_text('Standardized prevalence\nchange (%)');tx.set_position((.035,.060));tx.set_ha('left');tx.set_va('center');tx.set_fontsize(5.8)
        if tag=='2e':
            for t in ts:
                if 'Component' in t.get_text():
                    x,y=t.get_position(); t.set_position((min(.86,x+.03),max(.045,y-.005)))
        if tag=='2f':a.tick_params(axis='x',pad=.6)
        if tag=='3b':
            for t in ts:
                if '0.008' in t.get_text():t.set_color(TEAL);t.set_fontweight('bold')
        if tag in ['3g','3m']:
            for ax in axes:
                if not ax.images:continue
                m=np.ma.asarray(ax.images[0].get_array())
                if tag=='3m' and m.ndim==2 and m.size<=16:
                    for (ii,jj),val in np.ndenumerate(np.ma.filled(m,np.nan)):
                        if np.isfinite(val):ax.text(jj,ii,f'{val:.2f}',ha='center',va='center',color='white' if val>.60 else INK,fontsize=5.6,zorder=8,bbox=dict(fc=('#3D4474' if val>.6 else '#E8EEE8'),lw=0,pad=.1))
        if tag=='3l':
            for t in ts:
                if t.get_text() in ['FUT8','CHST3','SPOCK2']:t.set_color(BLUE if t.get_text()=='FUT8' else TEAL if t.get_text()=='CHST3' else PINK)
        if tag in ['4b','4d','4m','5k','7d','7f','S5a','S5d','S7b','S9i','S9n']:
            for ax in axes:
                if not ax.images:continue
                shape=ax.images[0].get_array().shape
                if len(shape)!=2:continue
                yt=[t.get_text() for t in ax.get_yticklabels()];xt=[t.get_text() for t in ax.get_xticklabels()]
                for i,lab in enumerate(yt):
                    if (tag=='4d' and lab=='Cartilage') or (tag in ['5k','S5d','S7b','S9n'] and lab=='CHST3') or (tag=='S9i' and 'R13 GAG'==lab) or (tag in ['7d','7f'] and lab.lower() in ['b3galt6','chst3 ki']):
                        ax.add_patch(Rectangle((-.48,i-.47),shape[1]-.04,.94,fill=False,ec=TEAL,lw=1.05,zorder=10))
                for i,lab in enumerate(xt):
                    if (tag=='4m' and lab=='ChonNP') or (tag=='S5a' and lab.lower()=='golgi'):
                        ax.add_patch(Rectangle((i-.47,-.48),.94,shape[0]-.04,fill=False,ec=TEAL,lw=1.,zorder=10))
        if tag=='4h':
            for tx in ts:
                if '0.68' in tx.get_text() or 'Pooled' in tx.get_text():tx.set_weight('bold')
            for ax in axes:
                b=ax.get_position();ax.set_position([b.x0,b.y0,b.width*.97,b.height])
        if tag=='5d':
            for ax in axes:
                for t in ax.texts:
                    if '0.57' in t.get_text() or '0.28' in t.get_text():
                        if isinstance(t,Annotation):continue
                        t.set_transform(ax.transAxes);t.set_position((.035,.91));t.set_ha('left');t.set_va('top');t.set_fontsize(5.7)
                        t.set_bbox(dict(fc='white',ec='none',alpha=.94,pad=.65));t.set_zorder(12)
            for t in fig.texts:
                if '0.57' in t.get_text() or '0.28' in t.get_text():t.set_bbox(dict(fc='white',ec='none',alpha=.94,pad=.65));t.set_zorder(20)
        if tag=='8a':
            for t in ts:
                if t.get_text().upper() in ['B3GALT6','B3GAT3','SMAD3','COL2A1']:
                    t.set_color(INK);t.set_weight('bold');t.set_zorder(15);t.set_bbox(dict(fc='white',ec='none',alpha=.94,pad=.55))
                    if isinstance(t,Annotation) and t.arrow_patch:t.arrow_patch.set_color(INK);t.arrow_patch.set_linewidth(.55)
        if tag in ['S8c','S2j','S2l','S5f','S6f','8f','6e','6k']:
            for ax in axes:
                if not ax.images:continue
                mat=np.ma.filled(np.ma.asarray(ax.images[0].get_array()).astype(float),np.nan)
                if mat.ndim!=2 or mat.size>38 or max(mat.shape)>12 or len(ax.texts)>=mat.size*.6:continue
                for (y,x),v in np.ndenumerate(mat):
                    if np.isfinite(v):
                        col=ax.images[0].to_rgba(v);ink='white' if np.dot(col[:3],[.30,.59,.11])<.49 else INK
                        t=ax.text(x,y,format(v,'.0f' if tag in ['S2l','S6f'] else '.2f' if tag in ['S8c','S2j'] else '.1f'),ha='center',va='center',color=ink,fontsize=5.6)
        if tag in ['S3e','S4f']:
            for ax in axes:
                if ax.get_xscale()=='log':
                    v=[z for z in ([1,5,10,25,50] if tag=='S3e' else [1,3,5,10,15]) if min(ax.get_xlim())<=z<=max(ax.get_xlim())]
                    ax.set_xticks(v,labels=[str(i) for i in v]);ax.xaxis.set_minor_locator(NullLocator())
        if tag=='S3g':
            for ax in axes:
                labs=[y.get_text() for y in ax.get_yticklabels()]
                if any('mM' in x for x in labs):ax.set_yticks(ax.get_yticks(),[x.replace('0.5mM','0.5 mM') for x in labs])
        if tag in ['2k','4f','S2k','S3f','S4h','S6i','S7l','S9f','S8k','S8l']:
            if tag=='S4h':a.axhline(1,c=GREY,lw=.6,ls=':')
            elif tag in ['S8k','S8l']:a.axvline(.6,c=GREY,lw=.6,ls=':')
            elif tag=='S9f':a.axvline(.8,c=GREY,lw=.7,ls=':')
            elif tag in ['S2k','S3f','S7l']:a.axvline(0,c=GREY,lw=.6,ls=':')
            elif tag=='S6i':a.axvline(0,c=GREY,lw=.6,ls=':');a.axhline(0,c=GREY,lw=.6,ls=':')
            else:a.axhline(0,c=GREY,lw=.6,ls=':')
        if tag in ['6a','7g','9c','9i']:
            for tx in ts:
                if tx.get_text() in ['PCOLCE','APOE','SOD1','THBS1','HYAL1','CHST3','CHST11','CHST3 · C6','CHST11 · C4']:
                    tx.set_color(TEAL if tx.get_text() in ['HYAL1','CHST3','CHST3 · C6'] else PINK);tx.set_weight('bold')

        if tag=='2d':a.set_ylabel('');fig.text(.96,.85,'Case rank',ha='right',fontsize=5.6,color=INK)
        if tag=='3e':a.set_xlabel('FinnGen log OR (ALT)',fontsize=5.7)
        if tag=='S1e':
            for axis in axes:
                labs=[t.get_text() for t in axis.get_xticklabels()]
                if 'NP/IAF' in labs:axis.set_xticks(axis.get_xticks(),[x.replace('NP/IAF','Trans.') for x in labs]);axis.tick_params(axis='x',labelrotation=28)
        if tag=='S3c':
            for tx in fig.findobj(__import__('matplotlib').text.Text):
                if tx.get_text()=='Above mock / WT increment':tx.set_text('Mock-adjusted / WT')
        if tag=='S6k':a.set_xlabel('SMAD3 slope per G',fontsize=5.8)
        if tag=='8f':
            for bx in axes:
                old=[t.get_text() for t in bx.get_xticklabels()]
                if any('Con-' in t for t in old):bx.set_xticks(bx.get_xticks(),[t.replace('Con-','C').replace('kPa-','P') for t in old])
        if tag=='8n':
            for bx in axes:
                old=[t.get_text() for t in bx.get_yticklabels()]
                if 'Load' in old:bx.set_yticks(bx.get_yticks(),[t.replace('Ctrl','C').replace('Load','P') for t in old])
        if tag=='S7l':
            from edition_readouts import source
            z=source(tag);z=z[(z.family=='regulon')&(z.method=='signed_rank')&z.eligible]
            for bx in list(fig.axes):fig.delaxes(bx)
            fig.set_layout_engine(None);a=fig.add_axes([.10,.19,.85,.56]);keys=sorted(z.key.unique())
            for j,(bg,q) in enumerate(z.groupby('background')):
                xp=np.array([keys.index(v) for v in q.key])+(j-.5)*.18
                a.vlines(xp,q.min_donor,q.max_donor,lw=.8,color=[BLUE,TEAL][j]);a.scatter(xp,q.mean_effect,c=[BLUE,TEAL][j],marker=['s','o'][j],s=9)
            a.axhline(0,color=GREY,lw=.5);a.set_xticks(range(len(keys)),['/'.join([v.split('|')[0][:2],('Δ' if 'depleted' in v else '')+v[-1]]) for v in keys]);a.tick_params(axis='both',labelsize=5.6,pad=.3)
            fig.text(.12,.84,'Gel − plastic · signed-rank score',fontsize=5.6);fig.text(.79,.84,'■ All  ● Gated',fontsize=5.6)
        if tag=='S9g':
            a.set_xlabel('');a.tick_params(axis='x',labelrotation=25,labelsize=5.6)

        if tag=='S3g':
            d=read('Expanded inputs/GlcAT acceptors').copy();d['mM']=d.concentration_label.str.replace('mM','',regex=False).str.strip().astype(float)
            a.clear()
            for jj,(sub,w) in enumerate(d.groupby('substrate_label')):
                for yy,(conc,z) in enumerate(w.groupby('mM')):
                    yv=yy+(jj-.5)*.19;a.scatter(z.value,np.full(len(z),yv)+np.linspace(-.045,.045,len(z)),s=7,alpha=.6,c=[TEAL,PINK][jj],label=sub.replace('-OMN','') if yy==0 else None)
                    a.plot(z.value.mean(),yv,'|',c=INK,ms=8)
            a.set(yticks=[0,1],yticklabels=['0.5 mM','1 mM'],xlabel='GlcAT-I activity (µmol/min/mg)',ylim=(-.45,1.45));a.legend(fontsize=5.6,ncol=2)
        if tag=='3l':
            v=read('Pathway atlas/Pathway gene association');hits=v[v.R13_P<.05/169].sort_values('R13_P')
            fig.text(.03,.035,'  ·  '.join(hits.gene.iloc[:4]),fontsize=5.6,color=INK)
            fig.text(.03,.102,'  ·  '.join(hits.gene.iloc[4:]),fontsize=5.6,color=INK)
            a.set_xlabel('GAG genes by module',fontsize=5.8);po=a.get_position();a.set_position([po.x0,po.y0+.11,po.width,max(.35,po.height-.12)])
        if tag=='S9b':
            v=read('Pathway atlas/Competitive gene tests').sort_values('P')
            q={'GAG_union':'All','GAG_union_minus_three_genes':'Excl. 3','CS-DS_assembly':'CS/DS','Core_-_matrix':'Core','HS_assembly':'HS','Keratan_synthesis':'KS','Linker':'Link','Other_GAG_pathway':'Other','Sulfate_placement':'Pos.','Sulfate_supply_-_PAPS':'PAPS','Turnover_-_desulfation':'Loss'}
            a.set_xticks(range(len(v)),[q[s] for s in v.VARIABLE],rotation=60,ha='right');a.set_xlabel('');b=a.get_position();a.set_position([b.x0,.36,b.width,.44])
        if tag=='S9a':
            for bx in axes:
                if bx is a:continue
                if bx.get_position().width>bx.get_position().height:
                    pos=bx.get_position();bx.set_position([.15,.115,.82,pos.height]);bx.set_xticks([0,1,2,3,4],['No probe','No IV','SMR','HEIDI <10','HEIDI ≥10']);bx.tick_params(labelsize=5.6)
        if tag=='S9c':
            q=read('Pathway atlas/Tissue specific prioritization')
            for gene,tissue,shift in [('SPOCK2','eQTLGen',(-15,2)),('FUT8','eQTLGen',(4,-4))]:
                z=q[(q.gene==gene)&(q.tissue==tissue)].iloc[0];a.annotate(gene,(-np.log10(z.p_HEIDI),-np.log10(z.p_HEIDI_EUR)),xytext=shift,textcoords='offset points',fontsize=5.6,color=INK,bbox=dict(facecolor='white',ec='none',alpha=.9,pad=.1))
        if tag in ['S1g','S1l']:
            for bx in axes:
                if not bx.images:continue
                if tag=='S1l':
                    ys=[t.get_text() for t in bx.get_yticklabels()]
                    for ri,v in enumerate(ys):
                        if v=='CHST3':bx.add_patch(Rectangle((-.45,ri-.45),bx.images[0].get_array().shape[1]-.1,.90,fill=False,ec=TEAL,lw=1.1))
                if tag=='S1g' and bx.images[0].get_array().shape[0]==8:
                    from edition_readouts import source
                    w=source('S1g');lab=[c for c in w if str(c).startswith('T')]
                    if len(lab)==8:bx.set_yticks(range(8),lab)
        if tag=='S8g':
            w=read('Age and turnover/Turnover parameter grid');w=w[(w.initial_ratio>10)&np.isclose(w.factor_6,.75)]
            for v0,color,sty in [(1,BLUE,'--'),(12.5,PINK,':')]:
                r=w[np.isclose(w.loss4_over_loss6,v0)].groupby('factor_4').threshold_supply_for_increased_6S.first()
                a.plot(r.index,r,color=color,ls=sty,lw=.9,label=f'k₄/k₆ = {v0:g}')
            a.legend(loc='upper left',fontsize=5.6)
        from edition_readouts import apply as add_readouts
        add_readouts(tag,fig,a,axes,ts)
        from compact_spatial import clear,site_profiles,atlas,mri
        from compact_states import donor_contrasts,correlation_orbit
        from compact_turnover import tissue_fold
        from compact_cell import state_map
        from compact_support import identification,decomposition,published
        custom={'4m':published,'5f':identification,'6h':decomposition,'4d':state_map,'4e':donor_contrasts,'5b':site_profiles,'5c':atlas,'5d':mri,'5k':correlation_orbit,'6b':tissue_fold}
        if tag in custom:
            clear(fig,p.letters[key],p.boxes[key]);custom[tag](fig)

    (PROOF/('Labels '+str(p.n)+'.json')).write_text(json.dumps(out,ensure_ascii=False,default=str),encoding='utf8')

