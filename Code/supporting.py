from studio import *

from support_design import *

from details import ref, rug, effect_rows

TEAL=C;RED=R;BLUE=B;GOLD=Y;GRAY=G;VIO=P;legend=minileg;remove_frame=clean

def cb(_,a,im,label):
 bar=a.figure.colorbar(im,ax=a,orientation='horizontal',fraction=.045,pad=.08,shrink=.67,aspect=30)
 bar.ax.tick_params(labelsize=5.7);bar.set_label(label,fontsize=6,pad=0) if False else bar.set_label(label,fontsize=6,labelpad=1)


def make_s1(p):
    d = t('Matched RNA differences')
    cohorts = list(dict.fromkeys(d.source))
    markers = [('B3GALT6', BLUE, 's'), ('B3GAT3', RED, 'D')]
    for j, ep in enumerate(['ACAN', 'COL2A1']):
        a = p.axis('ab'[j])
        for i, co in enumerate(cohorts):
            for h, (g, c, m) in enumerate(markers):
                r = d[(d.source == co) & (d.endpoint == ep) & (d.comparator == g)].iloc[0]
                yy = i + (h - 0.5) * 0.32
                if np.isfinite(r.delta_rho):
                    a.plot([r.CI95_low, r.CI95_high], [yy, yy], c=c, lw=1.1)
                    a.scatter(r.delta_rho, yy, marker=m, s=22, c=c, label=g if i == 0 else None)
                else:
                    a.text(0.9, yy, 'NE', color=GRAY, va='center', transform=a.get_yaxis_transform(), fontsize=7)
        a.axvline(0, ls=':', c=GRAY)
        a.set(yticks=range(len(cohorts)), yticklabels=cohorts, xlim=(-2.04, 2.04), ylim=(len(cohorts) - 0.35, -0.6), xlabel='CHST3 minus linker correlation')
        a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.16), ncol=2)
    a = p.axis('c')
    d = t('Independent NP peptides')
    ids = sorted(t('Independent NP acquisitions').source_specimen.unique())
    gs = ['CHST3', 'COL2A1', 'HAPLN1', 'BGN', 'DCN', 'LUM', 'PRELP']
    counts = d.groupby(['gene', 'specimen']).sequence.nunique().unstack(fill_value=0).reindex(index=gs, columns=ids, fill_value=0)
    assert counts.loc['CHST3'].sum() == 1 and counts.loc['CHST3', 'T092'] == 1
    a.imshow(counts, cmap=SEQ, aspect='auto')
    for i, j in np.ndindex(counts.shape):
        n = counts.iat[i, j]
        a.text(j, i, str(n), ha='center', va='center', color='white' if n > counts.values.max() * 0.65 else INK, fontsize=7.4)
    a.add_patch(Rectangle((ids.index('T092') - 0.48, -0.49), 0.96, 0.97, fc='none', ec=RED, lw=1.5))
    a.set(xticks=range(8), xticklabels=ids, yticks=range(7), yticklabels=gs, xlabel='Specimen code · distinct direct peptides')
    a.tick_params(axis='x', rotation=45)
    a = p.axis('d')
    ex = t('Explant identification check')
    pairs = ex.pivot(index='donor', columns='compartment', values='protein_unique_peptides').reindex(index=['CDS151', 'CDS152', 'DS80'], columns=['AF', 'NP'])
    ok = ex.pivot(index='donor', columns='compartment', values='meets_two_peptide_gate').reindex_like(pairs)
    a.imshow(pairs, cmap=SEQ, vmin=0, vmax=6, aspect='auto')
    for i, j in np.ndindex(pairs.shape):
        n = pairs.iat[i, j]
        a.text(j, i, str(n), ha='center', va='center', fontsize=9, weight='bold', color='white' if n > 3 else INK)
        if ok.iat[i, j]:
            a.add_patch(Rectangle((j - 0.48, i - 0.47), 0.96, 0.94, fill=False, edgecolor=RED, lw=1.5))
    a.set(yticks=range(3), yticklabels=pairs.index, xticks=[0, 1], xticklabels=['AF', 'NP'], xlabel='Protein-unique peptides · 7-day culture')
    remove_frame(a)
    a = p.axis('e')
    proteins = t('Protein background contrasts')
    target = proteins[proteins.accession == 'Q7LGC8'].iloc[0]
    refs = proteins[(proteins.eligible == True) & (proteins.accession != 'Q7LGC8')]
    for zz, col, lab in [(refs, BLUE, 'All comparable (249)'), (refs[refs.matched_rank <= 100], TEAL, 'Abundance-matched (100)')]:
        vals = np.sort(zz.two_spine_effect)
        a.step(vals, 100 * np.arange(1, len(vals) + 1) / len(vals), where='post', c=col, lw=1.4, label=lab)
    a.axvline(target.two_spine_effect, c=RED, lw=1.35, ls='--')
    a.set(xlabel='Equal-spine median contrast (log2)', ylabel='Cumulative fraction (%)')
    a.legend(loc='lower right', fontsize=6.5)
    a.text(0.03, 0.92, 'CHST3  +0.98', transform=a.transAxes, color=RED, weight='bold')
    a = p.axis('f')
    z = t('Direct peptide level checks')
    order = ['L3/4', 'L4/5', 'L5/S1']
    for j, (k, col, mark) in enumerate([(1, GOLD, 's'), (2, TEAL, 'o'), (3, VIO, '^')]):
        zz = z[z.min_sequences == k].set_index(['spine', 'level'])
        for i, (sp, lvl) in enumerate([(sp, lvl) for sp in ['young', 'aged'] for lvl in order]):
            val = zz.loc[(sp, lvl), 'relative_log2_ratio']
            if np.isfinite(val):
                a.scatter(val, i + (j - 1) * 0.14, c=col, marker=mark, s=18, label=str(k) + ' peptides' if i == 0 else None)
    a.set(yticks=range(6), yticklabels=[y + ' ' + lv for y in ['16 y', '59 y'] for lv in order], ylim=(5.6, -0.6), xlabel='Centred direct peptide contrast (log2)')
    a.axvline(0, c=GRAY, lw=0.65, ls=':')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.23), ncol=3, fontsize=6.2, columnspacing=0.4)

def make_s2(p):
    v = t('Workbook RNA donor inputs')
    c = t('Donor verification')
    for j, cohort in enumerate(['GSE153066', 'GSE70362']):
        a = p.axis('ab'[j])
        wide = v[v.source == cohort].pivot(index='donor', columns='gene', values='expression').rank()
        for target, col, mk in [('ACAN', TEAL, 'o'), ('COL2A1', VIO, 'D')]:
            a.scatter(wide.CHST3, wide[target], c=col, marker=mk, s=24, alpha=0.75, label=target)
        a.set(xlabel='CHST3 expression rank', ylabel='Matrix transcript rank')
        legend(a)
    for j, target in enumerate(['ACAN', 'COL2A1']):
        a = p.axis('cd'[j])
        d = c[c.target == target]
        for i, row in enumerate(d.itertuples()):
            if np.isnan(row.rho):
                a.text(0, i, 'NE', color=GRAY, va='center')
                continue
            a.hlines(i, row.LOO_min, row.LOO_max, color=BLUE, lw=2.0)
            a.scatter(row.rho, i, s=22, c=TEAL)
        a.axvline(0, color=GRAY, ls=':', lw=0.6)
        a.set(yticks=range(len(d)), yticklabels=[f'{s} ({n})' for s, n in zip(d.cohort, d.n)], xlim=(-0.55, 1.05), ylim=(len(d) - 0.5, -0.5), xlabel='Spearman ρ and leave-one-donor-out range')

def make_s3(p):
    keys = ['cell_lysate_B3GALT6_activity', 'endogenous_GAG', '4MUX_nominal_lower', '4MUX_nominal_higher', 'cotransfected_decorin_His']
    labels = ['Lysate activity', 'Endogenous GAG', '4-MUX · low', '4-MUX · high', 'Decorin GAG']
    gs = ['H7-WT', 'H7-Y182C', 'H7-D207H', 'H7-G217S', 'H7-GlcAT-I', 'H7-Mock']
    d = t('H7 acceptor means')
    v = d.pivot(index='group', columns='readout', values='WT_relative_mean_pct').loc[gs, keys]
    assert np.allclose(v.loc['H7-Y182C'].iloc[[0, 1, 4]], [1.3, 91.2, 95.5], atol=0.055) and np.allclose(v.loc['H7-GlcAT-I'].iloc[[2, 3, 4]], [94.1, 95.7, 20.7], atol=0.055)
    a = p.axis('a')
    im = a.imshow(v, aspect='auto', vmin=0, vmax=max(100, v.max().max()), cmap=SEQ.with_extremes(bad='#DADFE5'))
    for i, j in np.ndindex(v.shape):
        val = v.iat[i, j]
        a.text(j, i, 'Not assayed' if pd.isna(val) else f'{val:.1f}', ha='center', va='center', fontsize=9, weight='bold' if i in [1, 4] else 'normal', color='white' if val >= 70 else INK)
    a.set(yticks=range(6), yticklabels=[g[3:] for g in gs], xticks=range(5), xticklabels=labels)
    a.tick_params(length=0)
    cb(None, a, im, 'Percentage of the wild-type mean within each assay')
    a = p.axis('b')
    raw = t('H7 source values')
    cols = [BLUE, TEAL, RED]
    for i, (k, pre) in enumerate(zip([keys[0], keys[1], keys[4]], ['beta3', 'endogenous', 'radiolabeled decorin'])):
        r = raw[raw.endpoint.str.startswith(pre)]
        den = r[r.construct == 'H7-WT'].value.mean()
        c = r[r.construct == 'H7-Y182C'].value.dropna() / den * 100
        assert np.isclose(c.mean(), v.loc['H7-Y182C', k])
        a.scatter(c, i + np.linspace(-0.18, 0.18, len(c)), s=14, alpha=0.56, c=cols[i])
        a.scatter(c.mean(), i, s=33, c=cols[i], marker='D', edgecolor=INK, lw=0.5)
        a.text(0.97, i, f'{c.mean():.1f}%', ha='right', va='center', transform=a.get_yaxis_transform(), fontsize=8.5, weight='bold')
    a.axvline(100, ls=':', c=GRAY, lw=0.7)
    a.set(yticks=range(3), yticklabels=['Lysate', 'Endogenous', 'Decorin'], ylim=(2.5, -0.55), xlabel='Source entries (% assay WT)')
    a.set_xlim(-7, 210)
    a = p.axis('c')
    sens = t('H7 denominator verification').query("group=='H7-GlcAT-I'").set_index('readout').loc[keys[2:]]
    for i, (_, r) in enumerate(sens.iterrows()):
        a.hlines(i, r.WT_increment_percent, r.WT_percent, color='#ADC0C4', lw=2)
        a.scatter(r.WT_percent, i, marker='o', c=TEAL, s=29, label='Relative to WT' if i == 0 else None)
        a.scatter(r.WT_increment_percent, i, marker='D', facecolor='white', edgecolor=RED, s=28, label='Above mock / WT increment' if i == 0 else None)
        a.text(r.WT_percent + 2.5, i - 0.09, f'{r.WT_percent:.1f}', fontsize=7, color=TEAL)
    a.axvline(0, color=GRAY, ls=':', lw=0.7)
    a.set(yticks=range(3), yticklabels=['4-MUX low', '4-MUX high', 'Decorin'], xlim=(-24, 112), ylim=(2.5, -0.55), xlabel='Assay-specific recovery (%)')
    a.legend(loc='upper center', bbox_to_anchor=(0.5, -0.22), ncol=1, fontsize=7)

def make_s4(p):
    d = t('CHO full matrix')
    gen = list(d.genotype.drop_duplicates())
    dk = d.assign(row=d.gag_class + ' / ' + d.analyte)
    rr = list(dk.row.drop_duplicates())
    v = dk.pivot(index='row', columns='genotype', values='percent_WT').loc[rr, gen]
    a = p.axis('a')
    logs = np.log2(v / 100)
    im = a.imshow(logs, aspect='auto', cmap=DIV.with_extremes(bad='#E4E8EB'), vmin=-3, vmax=3, interpolation='nearest')
    aux = dk[dk.ratio_status == 'WT dash']
    for r in aux.itertuples():
        a.scatter(gen.index(r.genotype), rr.index(r.row), marker='x', s=16, c=INK, lw=0.8)
    a.axhline(7.5, c='white', lw=2)
    a.set(yticks=range(17), yticklabels=[s.replace('CS_DS / ', 'CS/DS  ').replace('HS / ', 'HS  ') for s in rr], xticks=range(41), xticklabels=gen)
    a.tick_params(axis='x', rotation=90, labelsize=6.6)
    a.tick_params(axis='y', labelsize=7)
    remove_frame(a)
    cb(None, a, im, 'log2(genotype / analyte-specific WT), clipped at ±3 · grey = source dash · × = WT unavailable')
    a = p.axis('b')
    vals = aux.sort_values('value')
    a.barh(range(len(vals)), vals.value, color=GOLD, height=0.56)
    a.set_yticks(range(len(vals)), [f'{r.genotype} · {r.analyte}' for r in vals.itertuples()], fontsize=7)
    a.set_xlabel('Reported amount (pmol)')
    a = p.axis('c')
    tot = d[(d.analyte == 'Total') & d.genotype.isin(['WT', 'B3galt6', 'B3gat3'])].pivot(index='genotype', columns='gag_class', values='percent_WT').loc[['WT', 'B3galt6', 'B3gat3']]
    for j, (k, col, mk) in enumerate([('CS_DS', TEAL, 'o'), ('HS', VIO, 'D')]):
        a.scatter(tot[k], np.arange(3) + (j - 0.5) * 0.17, c=col, marker=mk, s=30, label=k.replace('_', '/'))
    a.text(3, 2, 'Source dashes', va='center', color=GRAY, fontsize=7)
    a.set(yticks=range(3), yticklabels=tot.index, ylim=(2.6, -0.6), xlim=(-4, 106), xlabel='Total product (% of class WT)')
    legend(a, ncol=2)

def make_s5(p):
    gs = ['B3GALT6', 'B3GAT3', 'CHST3', 'SMAD3', 'PAPSS1', 'PAPSS2']
    locs = ['Golgi apparatus', 'Cytosol', 'Nucleoplasm', 'Nucleoli rim', 'Mitotic chromosome', 'Mitochondria', 'Vesicles', 'Basal body', 'Primary cilium transition zone']
    a = p.axis('a')
    abbr = ['Golgi', 'Cytosol', 'Nucleoplasm', 'Nucleolar rim', 'Mitotic chr.', 'Mitochondria', 'Vesicles', 'Basal body', 'Ciliary TZ']
    a.set(yticks=range(6), yticklabels=gs, xticks=range(9), xticklabels=abbr, xlim=(-0.5, 8.5), ylim=(5.5, -0.5))
    a.tick_params(axis='x', rotation=40)
    a.grid(lw=0.4, alpha=0.33)
    a.set_axisbelow(True)
    data = {j['gene_symbol']: j for p in SRC.glob('HPA ENSG*.json') for j in [json.loads(p.read_bytes())]}
    for i, g in enumerate(gs):
        j = data[g]
        if not j['main_locations']:
            a.text(3.8, i, 'Pending cell analysis', ha='center', va='center', fontsize=7, color=GRAY)
        for col, key, m in [(TEAL, 'main_locations', 'o'), (VIO, 'additional_locations', 's')]:
            for l in j.get(key) or []:
                a.scatter(locs.index(l), i, c=col, s=30, marker=m, zorder=3)
    a.set_xlabel('●  main location      ■  additional location')
    b = p.axis('b')
    ds = t('DIPPER six targets').set_index('gene').loc[gs]
    v = ds[['sites_quantified', 'central_quantified']].to_numpy()
    b.imshow(v / [66, 6], cmap=SEQ, vmin=0, vmax=1, aspect='auto')
    for i, g in enumerate(gs):
        for j, n in enumerate([66, 6]):
            b.text(j, i, f'{v[i, j]}/{n}' if ds.loc[g, 'matched_LFQ_group'] else 'No group', ha='center', va='center', color='white' if v[i, j] / n > 0.7 else INK, fontsize=7)
    b.set(yticks=range(6), yticklabels=gs, xticks=[0, 1], xticklabels=['All sites', 'Central NP'])
    remove_frame(b)
    a = p.axis('c')
    d = t('DIPPER six spatial entries')
    md = d[d.gene == 'CHST3'].copy()
    zones = ['NP', 'NP/IAF', 'IAF', 'OAF']
    md['zone_order'] = md.zone.map(dict(zip(zones, range(4))))
    md = md.sort_values(['donor', 'level', 'zone_order', 'run'])
    matrix = d.pivot(index='gene', columns='run', values='log2_LFQ').loc[gs, md.run]
    im = a.imshow(matrix, cmap=SEQ.with_extremes(bad='#E3E8ED'), aspect='auto', interpolation='nearest')
    a.set(yticks=range(6), yticklabels=gs, xticks=np.arange(6) * 11 + 5, xticklabels=[('59 y' if d == 'aged' else '16 y') + ' · ' + l for (d, l), gg in md.groupby(['donor', 'level'], sort=False)])
    for k in range(1, 6):
        a.axvline(k * 11 - 0.5, color='white', lw=2 if k == 3 else 0.9)
    a.set_xlabel('Site order within level: NP, transition, inner AF, outer AF')
    cb(None, a, im, 'Reported log2 LFQ · grey = unavailable')
    a = p.axis('d')
    z = d[d.zone == 'NP'].pivot(index='gene', columns='run', values='n_direct_unique').loc[gs, md.loc[md.zone == 'NP', 'run']]
    im = a.imshow(z, aspect='auto', cmap=SEQ, vmin=0, vmax=max(1, z.values.max()))
    for i, j in np.ndindex(z.shape):
        a.text(j, i, str(int(z.iat[i, j])), color='white' if z.iat[i, j] > 0.55 * z.values.max() else INK, ha='center', va='center', fontsize=8)
    a.set(yticks=range(6), yticklabels=gs, xticks=range(6), xticklabels=[('59 y' if d == 'aged' else '16 y') + ' · ' + l for d, l in zip(md.loc[md.zone == 'NP', 'donor'], md.loc[md.zone == 'NP', 'level'])])
    remove_frame(a)

def make_s6(p):
    a = p.axis('a')
    m = t('FG nominations').sort_values('union_component_mass')
    left = np.zeros(len(m))
    for col, lab, color in [('contact_only_mass', 'Contact', BLUE), ('model_only_mass', 'Model', GOLD), ('both_mass', 'Shared', TEAL)]:
        a.barh(range(len(m)), m[col], left=left, color=color, height=0.7, label=lab)
        left += m[col].to_numpy()
    a.set(yticks=range(len(m)), yticklabels=m.gene_symbol, xlabel='Component probability mass')
    a.tick_params(axis='y', labelsize=6.0)
    legend(a, fontsize=6)
    a = p.axis('b')
    d = t('FG tuples').query('exact_positive==True').sort_values('component_probability')
    a.barh(range(len(d)), d.component_probability, color=TEAL)
    a.set(yticks=range(len(d)), yticklabels=d.gene_symbol + ' · ' + d.v.str.split(':').str[1], xlabel='Component probability')
    a.tick_params(axis='y', labelsize=6.6)
    a = p.axis('c')
    a.barh(range(3), [45, 15, 46], color=[BLUE, TEAL, GOLD])
    a.set(yticks=range(3), yticklabels=['Contact only', 'Both', 'Model only'], xlabel='Number of component–gene pairs')
    a = p.axis('d')
    m = t('Reporter counts')
    a.barh(range(len(m)), m.measured, color='#A7BFBA')
    a.barh(range(len(m)), m.emVar, color=RED)
    a.set(yticks=range(len(m)), yticklabels=m.cell_type, xlabel='Measured variants · clay = emVar')

def make_s7(p):
    a = p.axis('a')
    q = t('Human tissue coverage').set_index('gene').loc[['B3GALT6', 'B3GAT3', 'CHST3', 'ACAN', 'COL2A1']]
    vals = q[['n_mild', 'n_severe']].to_numpy() / [18, 17]
    vals[:2] = np.nan
    a.imshow(vals, cmap=SEQ.with_extremes(bad='#E3E6E3'), vmin=0, vmax=1, aspect='auto')
    for (i, j), v in np.ndenumerate(vals):
        a.text(j, i, 'No group' if np.isnan(v) else f"{q.iloc[i][['n_mild', 'n_severe'][j]]:.0f}/{[18, 17][j]}", ha='center', va='center', color='white' if v > 0.7 else INK, fontsize=7)
    a.set(yticks=range(len(q)), yticklabels=q.index, xticks=[0, 1], xticklabels=['Mild', 'Severe'])
    remove_frame(a)
    a = p.axis('b')
    d = t('Disc enzyme coverage').query("region=='Central NP'")
    a.barh(range(len(d)), d.profiles_with_value, color=TEAL)
    a.set(yticks=range(len(d)), yticklabels=d.gene, xlim=(0, 7), xlabel='Quantified / 6 central sites')
    a = p.axis('c')
    v = t('Organelle references').iloc[:4]
    a.hlines(range(4), v.Q1_log2FC, v.Q3_log2FC, color='#ACC0BA', lw=2)
    a.scatter(v.median_log2FC, range(4), c=TEAL)
    a.set(yticks=range(4), yticklabels=['Golgi', 'ER stress', 'Unfolded proteins', 'ER'], xlabel='Median (IQR) log2 contrast')
    a.axvline(0, c=GRAY, ls=':', lw=0.6)
    a = p.axis('d')
    v = t('Paired gel cultures')
    keys = list(v.gene.drop_duplicates())
    for i, (don, w) in enumerate(v.groupby('donor')):
        a.scatter(np.arange(len(keys)) + 0.1 * (i - 1), w.set_index('gene').loc[keys].paired_log2_Gel_minus_TCPS, color=[TEAL, RED, GRAY][i], s=19, label=don)
    a.axhline(0, c=GRAY, lw=0.6)
    a.set(xticks=range(len(keys)), xticklabels=keys, ylabel='RNA log2 gel / plastic')
    a.tick_params(axis='x', rotation=55)
    legend(a, ncol=3, fontsize=6)
    a = p.axis('e')
    z = t('Direct peptide level checks').query('min_sequences==2')
    for i, row in enumerate(z.itertuples()):
        if np.isfinite(row.raw_log2_ratio):
            a.plot([i - 0.1, i + 0.1], [row.raw_log2_ratio, row.relative_log2_ratio], c=GRAY, lw=0.7)
            a.scatter(i - 0.1, row.raw_log2_ratio, edgecolor=GRAY, facecolor='white', s=18, label='Raw' if i == 0 else None)
            a.scatter(i + 0.1, row.relative_log2_ratio, c=TEAL, marker='D', s=20, label='Background-centred' if i == 0 else None)
        else:
            a.text(i, 0, 'NE', ha='center', fontsize=6.5)
    a.axhline(0, c=GRAY, lw=0.5, ls=':')
    a.set(xticks=range(len(z)), xticklabels=[i.spine + ' ' + i.level for i in z.itertuples()], ylabel='NP − outer AF (log2)')
    legend(a, ncol=2)