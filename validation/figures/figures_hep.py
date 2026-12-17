"""Heartbeat-evoked responses of one ds004696 participant (BrainBeats on iEEGLAB data), from the JSON that
hep_brainbeats_ds004696.m writes (sub-XX_hep_fig.json).
Usage: python figures_hep.py <sub-XX_hep_fig.json> <output png>"""
import json, sys, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

src, out = sys.argv[1], sys.argv[2]
INK, INK2, MUTED, GRID = '#0b0b0b', '#52514e', '#8a8984', '#e4e2dc'
BLUE, ORANGE, AQUA, LIGHT = '#2a78d6', '#eb6834', '#1baf7a', '#d9d7d0'
DIV = LinearSegmentedColormap.from_list('div', ['#1c5cab', '#86b6ef', '#f0efec', '#f0a09f', '#b8302f'])
SEQ = LinearSegmentedColormap.from_list('seq', ['#f0efec', '#86b6ef', '#1c5cab', '#0b2a55'])
plt.rcParams.update({'font.family': ['Segoe UI', 'Arial', 'DejaVu Sans'], 'font.size': 8.5, 'axes.titlesize': 9,
                     'axes.edgecolor': MUTED, 'axes.labelcolor': INK2, 'xtick.color': INK2, 'ytick.color': INK2,
                     'axes.spines.top': False, 'axes.spines.right': False, 'axes.titlelocation': 'left',
                     'axes.titleweight': 'bold', 'legend.frameon': False, 'savefig.dpi': 220})

J = json.load(open(src))
lab = J['labels']; t = np.array(J['hep_times']); z = np.array(J['z']); sig = np.array(J['sig']) > 0
hep = np.array(J['hep']); lo = np.array(J['null_lo']); hi = np.array(J['null_hi'])
tfc = list(np.atleast_1d(J['tf_contacts']))
lead = [re.sub(r'^(\D*)\d.*$', r'\1', s) for s in lab]

fig = plt.figure(figsize=(7.0, 5.6))
gs = fig.add_gridspec(2, 3, height_ratios=[1.15, 1], hspace=0.6, wspace=0.8)

# a: contacts x latencies
ax = fig.add_subplot(gs[0, :])
lim = np.ceil(np.nanmax(np.abs(z)))
im = ax.pcolormesh(t, np.arange(len(lab)), z, cmap=DIV, vmin=-lim, vmax=lim, shading='nearest', rasterized=True)
ax.contour(t, np.arange(len(lab)), sig.astype(float), levels=[0.5], colors=INK, linewidths=0.9)
starts = [i for i in range(len(lab)) if i == 0 or lead[i] != lead[i - 1]]
for i in starts[1:]:
    ax.axhline(i - 0.5, color='white', lw=0.4)
ax.set_yticks(starts); ax.set_yticklabels([lead[i] for i in starts], fontsize=6)
ax.invert_yaxis(); ax.axvline(0, color=INK2, lw=0.6, ls=':')
ax.set(xlabel='Time from the R-peak (ms)', ylabel='Bipolar pairs, by lead')
ax.set_title(f'a  HEP of {len(lab)} bipolar pairs against 1000 surrogate heartbeat trains', loc='left')
fw = [i for i in range(len(lab)) if sig[i].any()]
groups = []
for i in fw:
    if groups and i - groups[-1][-1] <= 3: groups[-1].append(i)
    else: groups.append([i])
for g in groups:
    x = max(t[sig[i]].max() for i in g) + 12
    ax.text(x, np.mean(g), ', '.join(lab[i] for i in g), va='center', fontsize=6.5, color=INK)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.07); cb.set_label('z', color=INK2); cb.outline.set_visible(False)

# b: HEP of the family-wise insular pairs, surrogate bands, ECG for timing
ax = fig.add_subplot(gs[1, 0])
show = [i for i in tfc if sig[i].any() and t[sig[i]].min() < 450][:2]
cols = [INK, BLUE]
et, ecg = np.array(J['ecg_times']), np.array(J['ecg'])
m = (et >= t[0]) & (et <= t[-1])
scale = 0.8 * np.max(np.abs(hep[show])) / np.max(np.abs(ecg[m]))
ax.plot(et[m], ecg[m] * scale, color=MUTED, lw=0.8, zorder=0, label='ECG (scaled)')
for k, c in zip(show, cols):
    ax.fill_between(t, lo[k], hi[k], color=c, alpha=0.12, lw=0)
    ax.plot(t, hep[k], color=c, lw=1.2, label=lab[k])
ylo = min(np.min(hep[show]), np.min(lo[show])) * 1.15
for j, (k, c) in enumerate(zip(show, cols)):
    tt = np.where(sig[k], ylo - j * 0.35, np.nan)
    ax.plot(t, tt, color=c, lw=2.5, solid_capstyle='butt')
ax.axvline(0, color=INK2, lw=0.6, ls=':'); ax.axhline(0, color=GRID, lw=0.8, zorder=0)
ax.set(xlabel='Time (ms)', ylabel='HEP (µV)'); ax.legend(fontsize=6.5, loc='upper left', bbox_to_anchor=(-0.05, -0.3), ncol=2, handlelength=1.2, columnspacing=0.8)
ax.set_title('b  HEP, lead LK', loc='left')

# c, d: HRSP (HEP subtracted) and HRPC of the pair with family-wise HRPC
hrpc_sig = [np.array(x) > 0 for x in J['hrpc_sig']]
j = int(np.argmax([s.sum() for s in hrpc_sig]))
k = tfc[j]
tf_t, fr = np.array(J['tf_times']), np.array(J['freqs'])
H, C = np.array(J['hrsp'][j]), np.array(J['hrpc'][j])
ax = fig.add_subplot(gs[1, 1])
hl = np.nanmax(np.abs(H))
im = ax.pcolormesh(tf_t, fr, H, cmap=DIV, vmin=-hl, vmax=hl, shading='nearest', rasterized=True)
if (np.array(J['hrsp_sig'][j]) > 0).any():
    ax.contour(tf_t, fr, np.array(J['hrsp_sig'][j], float), levels=[0.5], colors=INK, linewidths=0.9)
ax.axvline(0, color=INK2, lw=0.6, ls=':'); ax.set(xlabel='Time (ms)', ylabel='Frequency (Hz)')
ax.set_title(f'c  HRSP, {lab[k]}' + ('' if (np.array(J['hrsp_sig'][j]) > 0).any() else ' (n.s.)'), loc='left')
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label('dB', color=INK2); cb.outline.set_visible(False)
ax = fig.add_subplot(gs[1, 2])
im = ax.pcolormesh(tf_t, fr, C, cmap=SEQ, vmin=0, vmax=np.nanmax(C), shading='nearest', rasterized=True)
ax.contour(tf_t, fr, hrpc_sig[j].astype(float), levels=[0.5], colors=ORANGE, linewidths=1.1)
ax.axvline(0, color=INK2, lw=0.6, ls=':'); ax.set(xlabel='Time (ms)', ylabel='Frequency (Hz)')
ax.set_title(f'd  HRPC, {lab[k]}', loc='left')
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label('PPC', color=INK2); cb.outline.set_visible(False)

fig.savefig(out, bbox_inches='tight'); plt.close(fig)
print('saved', out)
