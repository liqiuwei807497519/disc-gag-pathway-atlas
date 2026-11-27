"""Source-linked annotations for existing panels; leave uncertain clinical or causal labels out."""
import numpy as np,pandas as pd
from scipy.stats import spearmanr
from matplotlib.colors import to_rgba
from matplotlib.patches import Rectangle
from matplotlib import patheffects
from edition_panels import read,TEAL,PINK,BLUE,GREY,INK,LIGHT
def extra(tag,f,ax,axes,ts):
    def corner(txt,side='right',y=.96,axis=None):
        a=axis or ax;x=.98 if side=='right'else .03
        a.text(x,y,txt,transform=a.transAxes,ha=side,va='top',color=INK,weight='bold',fontsize=5.6,zorder=19,bbox=dict(fc='white',ec='none',alpha=.91,pad=.55))
    def annotate(x,y,lab,offset=(3,4),a=None):
        (a or ax).annotate(lab,(x,y),xytext=offset,textcoords='offset points',fontsize=5.6,color=INK,zorder=16,arrowprops=dict(arrowstyle='-',lw=.45,color=GREY),bbox=dict(fc='white',ec='none',alpha=.9,pad=.15))
    if tag=='1a':
        corner('+11.8 million','left');ax.fill_between([0,1],[58.6,70.4],y2=[58.6,58.6],color=TEAL,alpha=.07)
    if tag=='1c':
        z=read('Population endpoints').query("metric=='Prevalence' and sex=='Both' and table_kind=='country'");nx=z.n2023/1000;rr=z.r2023/1000
        ax.axvline(nx.median(),c=GREY,ls=':',lw=.5);ax.axhline(rr.median(),c=GREY,ls=':',lw=.5)
        for nm,lab,off in [('United States of America','US',(-14,4)),('Brazil','BRA',(-10,-7)),('Hungary','HUN',(3,2)),('Indonesia','IDN',(4,7))]:
            sel=z.location==nm
            if sel.any():annotate(nx[sel].iloc[0],rr[sel].iloc[0],lab,off)
    if tag=='1f':
        v=read('Population endpoints').query("location=='Global' and table_kind=='region' and metric=='DALY' and sex=='Both'").iloc[0];ax.axvline(v.r2023,c=GREY,ls='--',lw=.6)
    if tag=='1h':ax.axvspan(50,89,color=PINK,alpha=.05,zorder=-2)
    if tag=='1m':
        w=read('Population endpoints').query("sex=='Both' and table_kind=='country'");mat=w.pivot(index='location',columns='metric',values='n1990')
        if {'DALY','Prevalence'}<=set(mat.columns):
            v=np.sort((mat.DALY/mat.Prevalence).dropna());ax.step(v,np.arange(1,len(v)+1)/len(v)*100,c=GREY,ls='--',lw=.65)
    if tag=='2b':corner('25.0 percentage points','right',.91)
    if tag=='2g':
        for col in ax.collections:
            off=np.asarray(col.get_offsets())
            if off.shape==(5,2):
                for x,y in off:ax.annotate(f'{x:.1f}%',(x,y),xytext=(-2,3),textcoords='offset points',ha='right',fontsize=5.6)
    if tag=='2m':
        w=read('Population endpoints').query("table_kind=='country' and metric=='Prevalence'").pivot(index='location',columns='sex',values='r_relative_change_pct');corner(f'r = {w.Male.corr(w.Female):.2f}','left')
    if tag=='2h':
        bottom=ax.get_ylim();lo=min(bottom);hi=max(bottom);pos=hi+.85
        ax.scatter([16,59],[pos]*2,marker='D',c=BLUE,s=15);ax.set_yticks([*ax.get_yticks(),pos],[*[x.get_text() for x in ax.get_yticklabels()],'DIPPER']);ax.set_ylim((lo,pos+.5) if bottom[0]<bottom[1] else (pos+.5,lo))
    if tag in ['1e','1j']:
        for tx in ts:
            if tx.get_text() in ['China','India','USA','55.9%']:tx.set_weight('bold');tx.set_path_effects([patheffects.withStroke(linewidth=1.5,foreground='white')])
    if tag=='3e':
        v=read('MVP aligned loci');v=v[v.QC_status.astype(str).str.lower().isin(['pass','primary_pass','eligible'])]
        if len(v)==33:corner('r = %.2f'%v.FinnGen_beta_ALT.corr(np.log(v.MVP_OR_FinnGen_ALT)),'left')
    if tag=='3g':corner('Synovium H4 0.869','left',.95)
    if tag=='3i':
        d=read('Age and turnover/MVP transancestry meta');v=d[(d.I2>85)&(d.I2<86)&(d.k==3)]
        if len(v)==1:
            for tx in ts:
                if 'I²' in tx.get_text():tx.set_text(tx.get_text()+' · P = '+format(v.p_heterogeneity.iloc[0],'.2g'))
    if tag=='3k':corner('−27%','right',.96)
    if tag=='3n':
        for tx in ts:
            if tx.get_text()=='FinnGen':tx.set_text('FinnGen · 22 endpoints')
            if tx.get_text()=='UKB':tx.set_text('UKB · lipids / haemorrhoids')
    if tag=='4c':
        for tx in ts:
            if tx.get_text()=='Both':tx.set_text('Both 4.9%')
    if tag=='4d':
        d=read('Pathway atlas/Cell state tests').query("state=='Matrix cartilage' and signature=='R13 GAG matched'")
        for tx in ts:
            if tx.get_text()=='NP cohorts':tx.set_text('Cartilage-matrix contrast positive in 6/6 NP cohorts')
        for axis in axes:
            if 'Donor score' in axis.get_ylabel():
                labels=[s.get_text() for s in axis.get_xticklabels()];m={r.cohort.replace('GSE','G').replace('CNP000','C').replace('PRJCA0','P'):r.eligible_donors for r in d.itertuples()}
                axis.set_xticks(axis.get_xticks(),[s+'\n'+str(m[s]) if s in m else s for s in labels])
    if tag=='4e':corner('NP > AF: 10/33','left',.91)
    if tag=='4l':
        labels=ax.get_legend()
        if labels:
            for tx in labels.get_texts():tx.set_text(tx.get_text().replace('GSE70362','Bulk G70362').replace('GSE153066','scRNA G153066'))
    if tag=='5g':
        for tx in ts:
            if tx.get_text() in ['CS1','CS2']:tx.set_color(PINK);tx.set_fontweight('bold')
    if tag=='5i':corner('NP D − H: −0.39 SD','left',.93)
    if tag=='5m':ax.axvline(0,lw=.7,c=GREY,ls=':')
    if tag=='6i':
        d=read('Gurr matched levels').dropna(subset=['total_nmol_mg_dry_NP_over_AF','cs6_cs4_NP_over_AF']);corner('ρ = %.2f'%spearmanr(d.total_nmol_mg_dry_NP_over_AF,d.cs6_cs4_NP_over_AF).statistic,'left')
    if tag=='6g':ax.axhspan(min(ax.get_ylim()),1,facecolor=PINK,alpha=.045,zorder=-2)
    if tag=='6j':corner('NP: −11.8 pp','left',.91)
    if tag=='7a':corner('6S activity <0.1 in siblings','left',.93)
    if tag=='7c':corner('Higher CS · lower mono-6S','right',.96)
    if tag=='8e':
        for l in ax.lines:
            x=np.asarray(l.get_xdata()); 
            if len(x)>1 and np.all(x==x[0]):l.set_color(INK);l.set_linewidth(1.2)
    if tag=='8k':corner('BH q ≈ 0.066','left',.92)
    if tag=='9f':
        ax.axvline(1,c=GREY,lw=.7,ls='--')
    if tag=='9j':corner('Efficiency A/C: 8.6× · 12.5×','right',.97)
    if tag=='S1a':ax.axvspan(0,max(ax.get_xlim()),color=TEAL,alpha=.045,zorder=-2)
    if tag=='S2a' or tag=='S2b':corner('G153066 · 14 profiles' if tag=='S2a' else 'G70362 · 18 profiles','left')
    if tag=='S3l':
        for tx in ts:
            if tx.get_text() in ['B3galt6','Decorin']:tx.set_weight('bold')
    if tag=='S4b':corner('Chst3 KI · 47.1 pmol','left')
    if tag=='S4f':corner('8.6× / 12.5×','left')
    if tag=='S4i':
        d=read('CHO full matrix').query("gag_class=='CS_DS'").pivot(index='genotype',columns='analyte',values='value');z=pd.concat([100*d.D0a0/d.Total,100*d.D0a4/d.Total],axis=1).dropna()
        if len(z)>4:
            x,y=z.iloc[:,0],z.iloc[:,1];xx=np.linspace(x.min(),x.max(),80);ax.plot(xx,np.polyval(np.polyfit(x,y,1),xx),color=GREY,lw=.6,ls='--');corner(f'r = {x.corr(y):.2f}','right')
    if tag=='S5l':
        for col in ax.collections:
            pts=np.ma.asarray(col.get_offsets()).filled(np.nan)
            if len(pts)>25 and np.isfinite(pts).all():
                x,y=pts.T;xx=np.linspace(x.min(),x.max(),25);ax.plot(xx,np.polyval(np.polyfit(x,y,1),xx),color=GREY,lw=.65);corner('ρ = %.2f'%spearmanr(x,y).statistic,'left');break
    if tag=='S6a':ax.axvline(0,c=GREY,ls=':',lw=.55)
    if tag=='S6k':ax.set_xlabel('rs12901081 · SMAD3 RNA slope per G',fontsize=5.7)
    if tag=='S7k':
        w=read('Rat peptide effects');cols=[s for s in w if 'log' in s.lower()]
        if len(cols)==2:corner('r = %.2f'%w[cols[0]].corr(w[cols[1]]),'left')
    if tag=='S8e':corner('NP: 4.14× Liu  /  1.05× Martins','left')
    if tag=='S8i':
        for v in [145/16.9,12.5]:ax.axvline(v,ls=':',c=GREY,lw=.55)
    if tag=='S8j':corner('NP: 12.0 → 8.77 y','left')
    if tag=='S9g':
        lab={'XIII':'MSK','IV':'Endocr.','VI':'Neuro.','XII':'Skin','Quant.':'Quant.'};xs=ax.get_xticks();ax.set_xticks(xs,[lab.get(t.get_text(),t.get_text()) for t in ax.get_xticklabels()])
    if tag=='S9h':
        labels=[t.get_text().rstrip('0').rstrip('.') for t in ax.get_yticklabels()];names={'455':'Haemorrh.','272':'Lipoid','272.1':'Hyperlip.','272.11':'Hyperchol.'};ax.set_yticks(ax.get_yticks(),[names.get(v,v)for v in labels])
    if tag=='S9m':
        for bar in ax.patches:
            if hasattr(bar,'get_width') and abs(bar.get_width())<1 and bar.get_height()>100:ax.annotate(f'{bar.get_height()/1000:.1f}k',(bar.get_x()+bar.get_width()/2,bar.get_height()),xytext=(0,1),textcoords='offset points',ha='center',fontsize=5.6)

