"""Re-referencing schemes on every ds004696 participant: the paper's decisions reproduced at its settings, each
scheme's agreement with them, and effect sizes, with participants as the unit (mean over participants, 95%
t-interval with n - 1 degrees of freedom). Reads one folder per participant, as compare_references_ds004696,
matched_pipeline_ds004696, split_half_effects_ds004696 and tfce_schemes_ds004696 write them (ref_compare_sub01,
ref_compare_sub02, ...).
Writes participants.json and ref5_participants.png to the figure folder.
Usage: python figures_participants.py <folder holding ref_compare_subXX> <figure folder>
Needs NumPy, SciPy and Matplotlib."""
import sys, os, re, csv, json, glob
import numpy as np
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

root, out = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True)
INK, INK2, MUTED, GRID = '#0b0b0b', '#52514e', '#8a8984', '#e4e2dc'
BLUE, ORANGE, GREY = '#2a78d6', '#eb6834', '#a3a29c'
plt.rcParams.update({'font.family': ['Segoe UI', 'Arial', 'DejaVu Sans'], 'font.size': 8.5, 'axes.titlesize': 9,
                     'axes.edgecolor': MUTED, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlelocation': 'left',
                     'axes.titleweight': 'bold', 'legend.frameon': False, 'savefig.dpi': 200})
NAMES = {'none': 'Recording reference', 'car': 'Common average', 'hapwave': 'Lowest-variance 20% (published)',
         'carla': 'CARLA', 'ica_fieldtrip': 'ICA', 'ica': 'ICA, normalized weights'}
PUBREF = 'hapwave'


def load(f):
    return json.load(open(f, encoding='utf-8')) if os.path.isfile(f) else None


def rows(f):
    return list(csv.DictReader(open(f, encoding='utf-8'), delimiter='\t'))


def num(x):
    try:
        return float(x)
    except ValueError:
        return float('nan')


def tci(x):
    """Mean over participants and its 95% t-interval (n - 1 df)."""
    x = np.asarray([v for v in x if v is not None and np.isfinite(v)], float)
    if x.size < 2:
        return dict(n=int(x.size), mean=float(x.mean()) if x.size else None, ci=None)
    h = stats.t.ppf(0.975, x.size - 1) * x.std(ddof=1) / np.sqrt(x.size)
    return dict(n=int(x.size), mean=float(x.mean()), ci=[float(x.mean() - h), float(x.mean() + h)],
                n_above_zero=int((x > 0).sum()), n_below_zero=int((x < 0).sum()))


def published_effects(d):
    """Mean d per scheme on the published pairs with and without a response, and the difference from the
    published reference pair by pair (the pairs both analyses test, as summary.json)."""
    pub = {}
    f = os.path.join(d, f'pairs_{PUBREF}.tsv')
    if not os.path.isfile(f):
        return {}
    for r in rows(f):
        if r['pub_tested'] in ('1', '1.0') and np.isfinite(num(r['significant'])):
            pub[(r['site'], r['channel'])] = num(r['pub_significant']) == 1
    D = {}
    for s in NAMES:
        f = os.path.join(d, f'effects_{s}.tsv')
        if os.path.isfile(f):
            D[s] = {(r['site'], r['channel']): num(r['d']) for r in rows(f)}
    if PUBREF not in D:
        return {}
    res = {}
    for s in D:
        o = {}
        for lab, want in (('resp', True), ('non', False)):
            k = [p for p, v in pub.items() if v == want and np.isfinite(D[s].get(p, np.nan))
                 and np.isfinite(D[PUBREF].get(p, np.nan))]
            o[lab] = float(np.mean([D[s][p] for p in k])) if k else None
            o['diff' if want else 'diff_non'] = float(np.mean([D[s][p] - D[PUBREF][p] for p in k])) if k else None
            o['n_' + lab] = len(k)
        res[s] = o
    return res


subs = sorted(d for d in glob.glob(os.path.join(root, 'ref_compare_sub*'))
              if os.path.isdir(d) and re.fullmatch(r'ref_compare_sub\d+', os.path.basename(d)))   # not copies
P = {}
for d in subs:
    sub = 'sub-' + os.path.basename(d)[len('ref_compare_sub'):]
    summ, matched, sh, tf = (load(os.path.join(d, f)) for f in ('summary.json', 'matched_summary.json',
                                                                'split_half_summary.json', 'tfce_summary.json'))
    if summ is None:
        continue
    summ = summ if isinstance(summ, list) else [summ]
    p = dict(schemes={r['scheme']: r for r in summ})
    if matched:
        matched = matched if isinstance(matched, list) else [matched]
        p['matched'] = {r['variant']: r for r in matched}
    if sh:
        p['split_half'] = {r['scheme']: r for r in sh['schemes']}
        p['split_half_info'] = {k: sh[k] for k in ('n_sites', 'n_pairs_fold', 'n_resp_fold')}
    if tf:
        p['tfce'] = {r['scheme']: r for r in tf['schemes']}
    p['effects'] = published_effects(d)
    P[sub] = p
print('participants', list(P))

# ---------- per participant, then over participants ----------
G = dict(participants=list(P), schemes={}, matched={})
for s in NAMES:
    g = {}
    for key, get in [
            ('same_decision_pct', lambda p: p['schemes'].get(s, {}).get('same_decision_pct')),
            ('pairs_significant', lambda p: p['schemes'].get(s, {}).get('pairs_significant')),
            ('d_resp_minus_published', lambda p: p['effects'].get(s, {}).get('diff')),
            ('d_non_minus_published', lambda p: p['effects'].get(s, {}).get('diff_non')),
            ('split_half_resp_minus_published', lambda p: p.get('split_half', {}).get(s, {}).get('diff')),
            ('split_half_non_minus_published', lambda p: p.get('split_half', {}).get(s, {}).get('diff_non')),
            ('tfce_pairs_significant', lambda p: p.get('tfce', {}).get(s, {}).get('pairs_significant')),
            ('tfce_same_decision_pct', lambda p: p.get('tfce', {}).get(s, {}).get('same_decision_pct')),
            ('tfce_same_as_crp_pct', lambda p: p.get('tfce', {}).get(s, {}).get('same_as_crp_pct')),
            ('tfce_only_tfce', lambda p: p.get('tfce', {}).get(s, {}).get('significant_only_tfce')),
            ('crp_published_significant', lambda p: p.get('tfce', {}).get(s, {}).get('crp_significant'))]:
        vals = {sub: get(p) for sub, p in P.items()}
        g[key] = dict(per_participant=vals, **tci(list(vals.values())))
    G['schemes'][s] = g
for v in ('paper_epochs', 'paper', 'statistics', 'preprocessing', 'part_a_paper_ref', 'part_a'):
    per = {sub: p.get('matched', {}).get(v) for sub, p in P.items()}
    per = {k: x for k, x in per.items() if x}
    if not per:
        continue
    G['matched'][v] = dict(
        per_participant={k: {f: x[f] for f in ('pairs_compared', 'same_decision_pct', 'kappa', 'respond_both',
                                                'respond_only_ieeglab', 'respond_only_published',
                                                'tR_same_sample_pct')} for k, x in per.items()},
        pairs_compared=int(sum(x['pairs_compared'] for x in per.values())),
        disagreements=int(sum(x['respond_only_ieeglab'] + x['respond_only_published'] for x in per.values())),
        same_decision_pct=tci([x['same_decision_pct'] for x in per.values()]))
json.dump(G, open(os.path.join(out, 'participants.json'), 'w', encoding='utf-8'), indent=1)
for v, m in G['matched'].items():
    print(f"{v:18s} {len(m['per_participant'])} participants, {m['pairs_compared']} pairs, "
          f"{m['disagreements']} disagreements, same decision {m['same_decision_pct']['mean']:.1f}%")
for s, g in G['schemes'].items():
    print(f"{s:14s} " + '  '.join(f"{k} {g[k]['mean']:+.2f} {np.round(g[k]['ci'], 2) if g[k]['ci'] else ''} "
                                  f"(n {g[k]['n']})" for k in g if g[k]['mean'] is not None))

# ---------- figure: agreement, and split-half effect sizes, per participant ----------
eff = [s for s in NAMES if G['schemes'][s]['same_decision_pct']['n'] > 0]
panels = [('same_decision_pct', 'a  Same decision as the paper', '% of the published pairs'),
          ('split_half_resp_minus_published', 'b  Effect size, responding pairs', "d minus the published reference's"),
          ('split_half_non_minus_published', 'c  Pairs without a response', "d minus the published reference's")]
fig, axs = plt.subplots(1, 3, figsize=(7.4, 0.6 + 0.36 * len(eff)), sharey=True, gridspec_kw={'wspace': 0.3})
y = np.arange(len(eff))
rng = np.random.default_rng(0)
for ax, (key, title, xl) in zip(axs, panels):
    if key != 'same_decision_pct':
        ax.axvline(0, color=MUTED, lw=0.8, zorder=0)
    for yy, s in zip(y, eff):
        g = G['schemes'][s][key]
        vals = np.array([v for v in g['per_participant'].values() if v is not None and np.isfinite(v)])
        if vals.size == 0 or (s == PUBREF and key != 'same_decision_pct'):
            continue
        ax.plot(vals, yy + rng.uniform(-0.18, 0.18, vals.size), 'o', color=GREY, ms=3.2, mec='white', mew=0.6,
                zorder=2)
        col = ORANGE if s == PUBREF else BLUE
        if g['ci']:
            ax.plot(g['ci'], [yy, yy], color=col, lw=2, solid_capstyle='round', zorder=3)
        ax.plot(g['mean'], yy, 'o', color=col, ms=5.5, mec='white', mew=1, zorder=4)
        if g['n'] < len(P):                       # fewer participants on this row: say how many
            ax.annotate(f"n = {g['n']}", (1.01, yy), xycoords=('axes fraction', 'data'), ha='left',
                        va='center', fontsize=6.5, color=INK2, annotation_clip=False)
    ax.set_title(title, fontsize=8.5); ax.set_xlabel(xl)
    ax.grid(axis='x', color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.spines['left'].set_visible(False); ax.tick_params(axis='y', length=0)
axs[0].set_yticks(y, [NAMES[s] for s in eff]); axs[0].invert_yaxis()
fig.text(0.99, -0.07, f'Grey: one dot per participant ({len(P)}; n given where fewer have the result). '
         f'Colour: mean over participants, 95% t-interval.',
         ha='right', va='top', fontsize=7, color=INK2)
fig.savefig(os.path.join(out, 'ref5_participants.png'), bbox_inches='tight'); plt.close(fig)
print('written', os.path.join(out, 'ref5_participants.png'))
