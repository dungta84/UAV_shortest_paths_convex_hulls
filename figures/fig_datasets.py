# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Hull reduction on the three OpenStreetMap data sets (r = 3 m).
Run from any folder; writes fig_datasets.pdf/.png to the current folder."""
import sys, json, pathlib, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
import pipeline
from pipeline import MPP
plt.rcParams.update({'font.family': 'serif', 'font.size': 8, 'pdf.fonttype': 42, 'hatch.linewidth': 0.4})

def add(ax, g, **kw):
    for p in ([g] if g.geom_type == 'Polygon' else list(g.geoms)):
        if p.geom_type != 'Polygon': continue
        v, c = [], []
        for ring in [p.exterior, *p.interiors]:
            a = np.asarray(ring.coords); v += list(a); c += [Path.MOVETO] + [Path.LINETO] * (len(a) - 2) + [Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(v, c), **kw))

SETS = [('q1_benthanh', 'District 1 (Ben Thanh)'), ('td_linhtrung', 'Thu Duc (Linh Trung)'), ('td_thaodien', 'Thu Duc (Thao Dien)')]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.7))
for ax, (name, title) in zip(axs, SETS):
    nb = pipeline.use_dataset(ROOT / 'data' / f'building_outlines_{name}.json')
    D = pipeline.setup(3.0)
    for x in D['REG']:
        if x['nedges'] <= 1: add(ax, x['poly'], fc=(0.35, 0.35, 0.35), ec='none', hatch='////', zorder=1)
        else: add(ax, x['poly'], fc=(0.85, 0.85, 0.85), ec='none', zorder=1)
    for o in D['OBS']: add(ax, o, fc=(0.6, 0.6, 0.6), ec='k', lw=0.25, zorder=2)
    for K in D['H']:
        h = np.asarray(K.exterior.coords); ax.plot(h[:, 0], h[:, 1], '--', color='C0', lw=0.4, zorder=3)
    J = json.load(open(ROOT / 'data' / f'building_outlines_{name}.json')); r = np.asarray(J['roi'])
    ax.plot(r[:, 0], r[:, 1], ':', color='C3', lw=0.5, zorder=0)
    filled = sum(1 for x in D['REG'] if x['nedges'] <= 1)
    ax.set_title(f'{title}\n{nb} buildings, {len(D["OBS"])} obstacles, {len(D["cl"])} clusters', fontsize=7)
    ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_xticks([]); ax.set_yticks([])
    x0, x1 = ax.get_xlim(); y1, y0 = ax.get_ylim()
    L = 100 / MPP; ax.plot([x0 + 15, x0 + 15 + L], [y1 - 15] * 2, 'k-', lw=1.3, solid_capstyle='butt', zorder=9)
    ax.text(x0 + 15 + L / 2, y1 - 22, '100 m', ha='center', va='bottom', fontsize=6.5, zorder=9,
            bbox=dict(fc='w', ec='none', pad=0.5, alpha=0.85))
fig.tight_layout(w_pad=0.5)
fig.savefig('fig_datasets.pdf', bbox_inches='tight'); fig.savefig('fig_datasets.png', dpi=200, bbox_inches='tight')
