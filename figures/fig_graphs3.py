# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Full visibility graph, tangent graph and proposed graph on the same area (r = 3 m).
Run from any folder; writes fig_graphs3.pdf/.png to the current folder."""
import sys, pathlib, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from shapely.ops import unary_union
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / 'src'))
from pipeline import run_case, star, MPP
plt.rcParams.update({'font.family': 'serif', 'font.size': 8, 'pdf.fonttype': 42, 'hatch.linewidth': 0.4})

out, data = run_case(3.0, 1, npairs=10, with_full=True)
D = data['D']; OBS = D['OBS']
FILLED = unary_union([x['poly'] for x in D['REG'] if x['nedges'] <= 1])

def add(ax, g, **kw):
    for p in ([g] if g.geom_type == 'Polygon' else list(g.geoms)):
        if p.geom_type != 'Polygon': continue
        v, c = [], []
        for ring in [p.exterior, *p.interiors]:
            a = np.asarray(ring.coords); v += list(a); c += [Path.MOVETO] + [Path.LINETO] * (len(a) - 2) + [Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(v, c), **kw))

X0, X1, Y0, Y1 = 470, 830, 250, 560          # window (pixels) shown in all panels
names = [('full', 'Full visibility graph'), ('convex', 'Tangent graph'), ('hull', 'Proposed graph')]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.75))
for ax, (n, title) in zip(axs, names):
    G = data['G'][n]; P = G['P']
    for o in OBS: add(ax, o, fc=(0.78, 0.78, 0.78), ec='k', lw=0.3, zorder=1)
    if n == 'hull':
        add(ax, FILLED, fc=(0.45, 0.45, 0.45), ec='k', lw=0.3, hatch='////', zorder=2)
    ax.add_collection(LineCollection(np.stack([P[G['I']], P[G['J']]], 1), colors='C0', linewidths=0.25, alpha=0.8, zorder=3))
    ax.plot(P[:, 0], P[:, 1], 'o', ms=1.2, color='C3', zorder=4)
    inwin = (P[:, 0] >= X0) & (P[:, 0] <= X1) & (P[:, 1] >= Y0) & (P[:, 1] <= Y1)
    ax.set_title(f'{title}\n{len(P)} nodes, {len(G["I"])} edges (whole map)', fontsize=7.5)
    ax.set_xlim(X0, X1); ax.set_ylim(Y1, Y0); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
L = 50 / MPP
axs[0].plot([X0 + 12, X0 + 12 + L], [Y1 - 12] * 2, 'k-', lw=1.5, solid_capstyle='butt', zorder=9)
axs[0].text(X0 + 12 + L / 2, Y1 - 16, '50 m', ha='center', va='bottom', fontsize=7, zorder=9,
            bbox=dict(fc='w', ec='none', pad=0.6, alpha=0.85))
fig.tight_layout(w_pad=0.6)
fig.savefig('fig_graphs3.pdf', bbox_inches='tight'); fig.savefig('fig_graphs3.png', dpi=200, bbox_inches='tight')
print({n: (len(data['G'][n]['P']), len(data['G'][n]['I'])) for n, _ in names})
