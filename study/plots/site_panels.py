"""Multicentre calibration and paired-alignment figures.
The same eight technical libraries per laboratory and protocol enter both recounts.
"""
from figures import *

SETTINGS = [(lab, method) for lab in ['Lab2', 'Lab5'] for method in K]
LIGHT = '#BBB7B5'


def _symbol(ax, x, y, forward=False, *, size=22, zorder=4):
    ax.scatter(x, y, marker='o' if forward else 's', s=size,
               facecolors=wine if forward else 'white',
               edgecolors='white' if forward else ink,
               lw=.45 if forward else .85, zorder=zorder)


def _comparison_key(f, y, labels):
    handles = [
        Line2D([], [], ls='none', marker='s', mec=ink, mfc='white', mew=.85, ms=4.4),
        Line2D([], [], ls='none', marker='o', mec='white', mew=.45, mfc=wine, ms=5.3)]
    f.legend(handles, labels, bbox_to_anchor=(.52, y), ncol=2, loc='center',
             borderpad=0, borderaxespad=0, handletextpad=.35, handlelength=1,
             columnspacing=2.5, fontsize=8.5, frameon=False)


def _setting_rows(ax, settings, show=True):
    n = len(settings)
    ax.set_ylim(n - .5, -.5)
    ax.set_yticks(np.arange(n), [k if show else '' for l, k in settings])
    ax.tick_params(axis='y', length=0, pad=4)
    if show:
        for j, (lab, _) in enumerate(settings):
            if j % 3 == 0:
                ax.annotate('Lab ' + lab[3:], (0, j+1), xycoords=ax.get_yaxis_transform(),
                            xytext=(-47, 0), textcoords='offset points', ha='right',
                            va='center', fontsize=8.3)
    for j in range(3, n, 3):
        ax.axhline(j-.5, lw=.6, color=grid, zorder=0)
    ax.spines['left'].set_visible(False)
    ax.set_axisbelow(True)


def second():
    """Calibration of previously published counts and full-depth recounts."""
    f = plt.figure(figsize=(7.1, 5.56))
    label(f, .009, .992, 'A', 'Eligible pairs among 43 standards')
    label(f, .512, .992, 'B', 'Error for 20 pairs shared by nine settings')
    label(f, .009, .470, 'C', 'Full depth across 48 libraries')
    label(f, .512, .470, 'D', 'Sign errors with and without miR-3184')

    estimates = table(13).query("cut == 10")
    keys = K + ['4N_NEXTflex', 'CleanTag', '4N_A', '4N_C', '4N_D', '4N_Xu']
    matrix = estimates.query("scope == 'available'").pivot(
        index='protocol', columns='lab', values='eligible').loc[keys]
    assert matrix.count().sum() == 25 and matrix.sum().sum() == 984
    a = f.add_axes([.138, .589, .344, .296])
    a.axis('off')
    a.set(xlim=(-.5, 8.5), ylim=(8.5, -.5))
    a.text(-.75, -1.03, 'Laboratory', ha='right', va='center', fontsize=8.4)
    for i, key in enumerate(keys):
        a.text(-.75, i, key, ha='right', va='center', fontsize=8.3)
    for j, name in enumerate(matrix.columns):
        a.text(j, -1.03, name[3:], ha='center', va='center', fontsize=8.4)
    # Blank positions represent combinations that were not assayed, never zeros.
    ramp = LinearSegmentedColormap.from_list('coverage', ['#FAF8F7', '#D3B0BE', wine])
    for i, j in np.ndindex(matrix.shape):
        val = matrix.iat[i, j]
        if pd.isna(val):
            a.text(j, i, '–', color='#82807F', size=7.8, ha='center', va='center')
            continue
        a.add_patch(Rectangle((j-.48, i-.475), .96, .95, facecolor=ramp((val-20)/23),
                              edgecolor='none'))
        a.text(j, i, str(int(val)), ha='center', va='center', fontsize=8.1,
               color='white' if val >= 37 else ink)
    for x, width in [(.5, 1), (2.5, 2)]:
        a.add_patch(Rectangle((x, -.5), width, 3, fill=False, ec=ink,
                              lw=1.15, clip_on=False))
    text(f, .264, .547, '984 of 1,075 estimates met the cutoff', 8.3, ink, False, 'center')

    a = f.add_axes([.658, .589, .323, .296])
    p = estimates.query("scope == 'cross9'").set_index(['lab', 'protocol'])
    settings = [(lab, method) for lab in sites for method in K]
    _setting_rows(a, settings)
    a.set(xlim=(0, .415), xticks=[0, .1, .2, .3, .4], xlabel='Median absolute error (log₂)')
    a.grid(axis='x', lw=.45, color=grid)
    for j, key in enumerate(settings):
        value = p.at[key, 'MedAE']
        a.plot([0, value], [j, j], lw=.65, color=LIGHT, zorder=1)
        _symbol(a, value, j, size=17)
        a.annotate(f'{value:.3f}', (value, j), xytext=(5, 0), textcoords='offset points',
                   va='center', fontsize=7.8, bbox=dict(fc='white', ec='none', pad=.12))

    # Coverage is matched across all six settings and both counting rules here.
    a = f.add_axes([.152, .147, .33, .253])
    c = table(17).query("scope == 'exact_mapped12' and cut == 10").set_index(
        ['lab', 'protocol', 'source'])
    _setting_rows(a, SETTINGS)
    a.set(xlim=(0, .5), xticks=np.arange(0, .51, .1),
          xlabel='Median absolute error, 16 shared pairs (log₂)')
    a.grid(axis='x', lw=.45, color=grid)
    for j, key in enumerate(SETTINGS):
        old, new = [c.at[(*key, src), 'MedAE'] for src in ['mapped', 'exact']]
        a.plot([old, new], [j, j], color='#827F7D', lw=.95, zorder=2)
        _symbol(a, old, j, size=21)
        _symbol(a, new, j, True, size=27)

    a = f.add_axes([.681, .147, .300, .253])
    cases = [(name, skip) for name in ['six_common', 'per_setting']
             for skip in ['none', 'hsa-miR-3184']]
    z = table(27).query("cut == 10").set_index(['scope', 'excluded', 'method'])
    a.set(ylim=(3.5, -.5), xlim=(0, 8.7), xticks=[0, 2, 4, 6, 8],
          xlabel='Wrong sign (%)')
    a.set_yticks(range(4), ['Shared pairs', 'Omit miR-3184', 'Per setting', 'Omit miR-3184'])
    a.tick_params(axis='y', length=0, pad=5)
    a.axhline(1.5, lw=.6, color=grid)
    a.set_axisbelow(True)
    a.grid(axis='x', lw=.45, color=grid)
    for j, key in enumerate(cases):
        for src, offset, accent in [('mapped', -.18, False), ('exact', .18, True)]:
            r = z.loc[(*key, src), :]
            x = 100*r.wrong_sign/r.direction_n
            y = j + offset
            a.plot([0, x], [y, y], lw=.75, color=LIGHT)
            _symbol(a, x, y, accent, size=21 if accent else 16)
            a.annotate(f'{int(r.wrong_sign)}/{int(r.direction_n)}', (x, y),
                       xytext=(5, 0), textcoords='offset points', va='center', size=7.8,
                       bbox=dict(fc='white', ec='none', pad=.1))
    platforms=table(15).groupby(["lab","protocol"]).instrument.unique()
    assert list(platforms.loc[("Lab5","TruSeq")])==["Illumina HiSeq 2500"]
    assert all(list(platforms[k])==["NextSeq 500"] for k in SETTINGS if k!=("Lab5","TruSeq"))
    text(f,.263,.515,"Lab 5 used HiSeq for TruSeq and NextSeq for the other two kits.",8.0,wine,False,"center")
    _comparison_key(f, .028, ['Published alignments', 'Exact forward inserts'])
    finish(f, 'Fig2_multisite')


def _allocate(ax, j, q):
    """Stack only colliding markers vertically, preserving measured shares exactly."""
    width = ax.get_window_extent().width * 72 / ax.figure.dpi
    step = ax.get_window_extent().height * 72 / ax.figure.dpi / 6
    xcoords = np.r_[q.both_share, q.forward_share]
    offsets = [None] * len(xcoords)
    used = []
    for i in np.argsort(xcoords, kind='stable'):
        x = width * xcoords[i] / 1.06
        near = [y for u, y in used if abs(u-x) < 3.1]
        for y in [-1.26, 1.26, -3.78, 3.78, -6.30, 6.30]:
            if all(abs(y-u)>2.50 for u in near):
                offsets[i] = y
                used.append((x, y))
                break
    assert all(y is not None and abs(y) < step*.45 for y in offsets)
    _symbol(ax, q.both_share, j+np.array(offsets[:8])/step, size=3.0)
    _symbol(ax, q.forward_share, j+np.array(offsets[8:])/step, True, size=8.0)


def third():
    """Audit strand assignment on the same 500,000 inserts from each library."""
    f = plt.figure(figsize=(7.1, 5.7))
    label(f, .009, .992, 'A', 'Fixed input of 24 million inserts')
    label(f, .514, .992, 'B', 'Absolute error by sequence context')
    label(f, .009, .562, 'C', 'Mixture contrast for miR-3184')
    label(f, .514, .562, 'D', 'miR-3184-3p versus miR-423-5p')
    t = tab(D/'orientation/pairs.tsv').query("scope == 'primary'")
    q = t.query("minimum_aligned >= 10")
    checks = tab(D/'orientation/sampling.tsv')
    assert len(checks) == 48 and checks.n_primary.eq(500_000).all()
    assert len(q) == 152 and q.flagged.sum() == 16 and q.nominal.abs().gt(1e-9).sum() == 139
    a = f.add_axes([.150, .658, .319, .206])
    _setting_rows(a, SETTINGS)
    a.set(xlim=(0, 55), xticks=[0, 10, 20, 30, 43], xlabel='Pairs covered by both alignments')
    a.spines['bottom'].set_bounds(0, 43)
    for j, (lab, k) in enumerate(SETTINGS):
        w = q[(q.lab == lab) & (q.protocol == k)]
        nonzero = int(w.nominal.abs().gt(1e-9).sum())
        a.barh(j, len(w), color=LIGHT, height=.50, edgecolor='none')
        a.barh(j, nonzero, color=ink, height=.50, edgecolor='none')
        a.text(len(w)+1, j, f'{nonzero}/{len(w)}', va='center', size=8.1)
    a.legend(handles=[Patch(color=ink, label='Nonzero contrast (139)'), Patch(color=LIGHT, label='Zero (13)')],
             loc='lower left', bbox_to_anchor=(-.28, 1.025), ncol=2, columnspacing=1.4,
             handlelength=1, handletextpad=.45, fontsize=8.2)
    a = f.add_axes([.667, .658, .236, .286])
    a.set(xlim=(-.13, 4.04), ylim=(-.13, 4.04), xticks=range(5), yticks=range(5),
          xlabel='Both strands (log₂)', ylabel='Forward only (log₂)')
    a.plot([0, 4], [0, 4], color='#817E7B', lw=.8, dashes=(4, 2.5))
    for flag, c, m, n in [(0, muted, 'o', 'Other pairs (136)'),
                          (1, wine, 'D', 'Complement (16)')]:
        w = q[q.flagged == flag]
        a.scatter(w.AE_both, w.AE_forward, marker=m, edgecolors='white' if flag else c,
                  facecolors=c if flag else 'none', lw=.45 if flag else .65, alpha=1 if flag else .75,
                  s=21 if flag else 14, label=n)
    a.legend(loc='upper left', bbox_to_anchor=(-.005, 1.015), handlelength=1,
             handletextpad=.3, frameon=False, fontsize=8.05)
    a = f.add_axes([.150, .286, .334, .211])
    _setting_rows(a, SETTINGS)
    a.set(xlim=(-3.32, 2.69), xticks=[-3, -2, -1, 0, 1, 2], xlabel='A − B contrast (log₂)')
    a.axvline(0, lw=.65, color='#928F8C')
    r = t.query("pair == 'hsa-miR-3184'").set_index(['lab', 'protocol'])
    expected = r.nominal.iloc[0]
    assert r.nominal.nunique() == 1
    a.axvline(expected, color=ink, lw=.85, dashes=(3, 2))
    a.text(expected, -.63, f'Expected {expected:+.2f}', va='bottom', ha='center', fontsize=7.8)
    for j, key in enumerate(SETTINGS):
        row = r.loc[key, :]
        low = row.minimum_aligned < 10
        a.plot([row.both, row.forward], [j, j], color=muted if low else '#8E8987',
               lw=.9, ls='--' if low else '-')
        _symbol(a, row.both, j)
        _symbol(a, row.forward, j, True, size=27)
    x = tab(D/'orientation/dyads.tsv').query(
        "scope == 'primary' and target == 'hsa-miR-3184-3p'")
    assert len(x) == 48 and x.SRR.nunique() == 48
    a = f.add_axes([.545, .286, .433, .211])
    _setting_rows(a, SETTINGS, show=False)
    a.set(xlim=(-.03, 1.03), xlabel='Share assigned to miR-3184-3p')
    a.set_xticks([0, .25, .5, .75, 1], ['0%', '25%', '50%', '75%', '100%'])
    a.axvline(.5, lw=.8, dashes=(3, 2), color='#77736E')
    for j in [0, 1, 3, 4]:
        a.axhline(j+.5, color='#E3E0DE', lw=.38, zorder=0)
    for j, (lab, k) in enumerate(SETTINGS):
        w = x[(x.lab == lab) & (x.protocol == k)]
        assert len(w) == 8
        _allocate(a, j, w)
    _comparison_key(f, .205, ['Both strands', 'Forward only'])
    label(f, .009, .173, 'E', 'Absolute error after strand restriction')
    text(f, .872, .153, 'Wrong signs / nonzero contrasts', 8.25, ink, False, 'center')
    sensitivity=table(33).query('cut==10').set_index('subset')
    cols=[(.317,'Lower'),(.451,'Unchanged'),(.576,'Higher'),(.696,'Total'),(.814,'Both strands'),(.937,'Forward only')]
    for xcoord, head in cols:
        text(f,xcoord,.107,head,8.2,muted,False,'center')
    rule(f,.042,.98,.089)
    for y,num,desc in [(.071,'all','All eligible pairs'),(.043,'only','miR-3184 only'),(.015,'exclude3184','Without miR-3184')]:
        rr=sensitivity.loc[num] if num!='only' else sensitivity.loc['all']-sensitivity.loc['exclude3184']
        assert int(rr.improved+rr.tied+rr.worse)==int(rr.n)
        text(f,.046,y,desc,8.4)
        values=[int(rr.improved),int(rr.tied),int(rr.worse),int(rr.n),
                f'{int(rr.wrong_both)}/{int(rr.nonzero)}',f'{int(rr.wrong_forward)}/{int(rr.nonzero)}']
        for (xcoord, head),val in zip(cols,values):
            text(f,xcoord,y,str(val),8.6,wine if num=='only' else ink,False,'center')
    finish(f, 'Fig3_strands')


if __name__ == '__main__':
    second()
    third()
