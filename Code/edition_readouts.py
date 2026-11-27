"""Compute compact verified readouts, with captions carrying details from small panels."""
import numpy as np,pandas as pd,re,json
from functools import lru_cache
from scipy.stats import spearmanr
from edition_panels import ROOT,SRC,read,TEAL,PINK,BLUE,GREY,INK
from public_sources import files
from panel_sequence import letter_map
@lru_cache(maxsize=250)
def source(tag):
    n,k=tag[:-1],tag[-1];lookup=letter_map(n);key=next(a for a,b in lookup.items()if b==k)
    path=files(n,key)[0]
    return pd.read_csv(path,sep='\t')
def text_value(tag):
    if tag=='1b':
        m=source(tag).set_index('sex');z=m.cases2023-m.cases1990;return f'Women +{z.Female:.1f} M · men +{z.Male:.1f} M'
    if tag=='1l':
        v=read('Age and turnover/Verified global age components').query("sex=='Both'");r=v.loc[v.cases2023.idxmax()];return f'{int(r.age_start)}–{int(r.age_start)+4} y · {r.cases2023/1e6:.1f} M'
    if tag=='2c':
        d=source(tag).set_index('location').iloc[:,0];return f'{d.idxmin()} {d.min():+.0f} · {d.idxmax()} {d.max():+.0f}'
    if tag=='2e':
        m=read('Age and turnover/Verified global age windows');r=m[(m.sex=='Both')&m.window.astype(str).str.contains('50.*89',regex=True)].iloc[0];return f'50–89 y · +{r.net_change/1e6:.1f} M · {r.net_change_share*100:.1f}% of net growth'
    if tag=='2i':
        m=read('Age and turnover/Verified global age components').query("sex=='Both'");v=m[['growth','aging','rates']].sum()/m.net_change.sum()*100;return ' / '.join(f'{x:+.1f}%' for x in v)
    if tag=='3e':
        d=source(tag);r=d[(d.direction_concordant.notna())&(pd.to_numeric(d.MVP_OR_FinnGen_ALT,errors='coerce')>0)]
        return 'r = %.2f'%r.FinnGen_beta_ALT.corr(np.log(r.MVP_OR_FinnGen_ALT)) if len(r)==33 else ''
    if tag=='3j':
        d=source(tag);m=d[(d.rs4148932_C==1)&(d.rs4148941_A==1)&(d.rs1871452_A==1)].set_index('reference_panel').frequency;return '111 · EUR %.1f%% / EAS %.1f%%'%(100*m.EUR,100*m.EAS)
    if tag=='4a':
        d=source(tag).drop_duplicates(['donor','group']);return '  /  '.join(f'{g} n={len(z)}'for g,z in d.groupby('group'))
    if tag=='5a':
        d=read('DIPPER six spatial entries').query("gene=='CHST3'");m=d.groupby(['donor','level','zone']).log2_LFQ.median().unstack();v=(m.NP-m.OAF).groupby('donor').median();return f'Central contrast: 16 y +{v["young"]:.2f} · 59 y +{v["aged"]:.2f}'
    if tag=='5n':
        d=source(tag).set_index('region');return 'CS1 %.1f%% · CS2 %.1f%% (59 y)'%(100*d.loc['CS1','59 y'],100*d.loc['CS2','59 y'])
    if tag=='6h':
        z=source(tag).set_index('level').loc['L2/3'];return 'L2/3 · 6S fraction %.2f log₂'%z['6S molar fraction']
    if tag=='6j':
        r=source(tag).set_index('region').loc['NP'];return f'NP: {r.Older-r.Middle:+.1f} pp'
    if tag=='7n':
        d=source(tag).set_index('enzyme');return 'P / unmod. · %.1f / %.1f µM'%tuple(d.loc['B3GALT6',['phosphorylated','unphosphorylated']])
    if tag=='8a':
        d=read('Rat screen');z=d[d.q_value<.05];return f'q < 0.05 · ↑{(z.logFC>0).sum()}  ↓{(z.logFC<0).sum()}'
    if tag=='9a':
        w=read('GAG partner map').query("ligand in ['Dermatan Sulfate','Heparan sulfate','Chondroitin Sulfate A']");return f'{len(w.drop_duplicates(["ligand","gene"]))} ligand–protein pairs · {(w.groupby("gene").ligand.nunique()==3).sum()} shared proteins'
    if tag=='S1c':
        z=read('Protein background contrasts').query('eligible==True');v=z[z.accession=='Q7LGC8'].two_spine_effect.iloc[0];return 'CHST3 at %.1fth percentile'%(100*z.two_spine_effect.le(v).mean())
    if tag=='S1e':
        d=source(tag);val=d['By MS/MS'];return 'Direct MS/MS ≥ %.1f%%'%val.min()
    if tag=='S1m':
        z=source(tag);return 'Six positive levels · %d / %d proteins'%(z.loc[z.positive_levels==6,'protein_groups'].iloc[0],z.protein_groups.sum())
    if tag=='S3b':return 'Y182C · lysate / cellular endpoints'
    if tag=='S5d':
        z=read('DIPPER six spatial entries').query("gene=='CHST3' and zone=='NP'");return f'CHST3 · mean {z.n_direct_unique.mean():.1f} direct peptides'
    if tag=='S5h':
        z=source(tag).set_index('gene').loc['CHST3'];return f'CHST3 · {int(z.confirmed_sites)}/{int(z.available_sites)} confirmed'
    if tag=='S5j':
        z=source(tag);r=z[z.label=='NPH−AFH'].iloc[0];return f'Healthy leave-one-out: {r.omit_one_min:+.2f} to {r.omit_one_max:+.2f}'
    if tag=='S6e':
        z=source(tag);r=z.loc[z.fraction.idxmax()];return f'{r.source_cs_id.split(":")[0]} · {r.fraction:.0%} credible-set mass'
    if tag=='S6j':
        z=source(tag).groupby('set').dosage_r2.median();return 'Median r² · '+ ' / '.join(f'{v:.2f}'for v in z)
    if tag=='S7f':
        z=source(tag);hi=z.loc[z.within_group_r.abs().idxmax()];return f'{hi.gene1}/{hi.gene2} · r={hi.within_group_r:+.2f}'
    if tag=='S9j':
        z=source(tag);z=z[z.state=='Matrix cartilage'].pivot(index='cohort',columns='signature',values='contrast').dropna();return 'Across series · r = %.2f'%z.iloc[:,0].corr(z.iloc[:,1]) if z.shape[1]==2 else ''
    return ''
def apply(tag,f,a,axes,ts):
    val=text_value(tag)
    if not val:return
    if tag in ['2e','4a']:
        target=next((t for t in ts if ('67.0%' in t.get_text() if tag=='2e' else '60,878' in t.get_text())),None)
        if target is not None:
            target.set_text(val if tag=='2e' else 'GSE153066 · '+val);return
    if tag=='6j':
        for t in a.texts:
            if 'pp' in t.get_text():t.set_text(val);return
    # Align to the margin that already holds the panel letter, outside the data field.
    f.text(.975,.985,val,va='top',ha='right',fontsize=5.6,color=INK,
           bbox=dict(facecolor='white',alpha=.94,linewidth=0,pad=.4))

