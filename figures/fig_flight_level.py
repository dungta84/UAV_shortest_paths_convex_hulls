# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Figure for Section 3.1: buildings as vertical prisms, the flight level z0,
and the orthogonal projection onto the map plane.  Synthetic, illustrative scene."""
import itertools, numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from shapely.geometry import Polygon, LineString, Point, box
from shapely.ops import unary_union
from scipy.sparse.csgraph import dijkstra
from scipy.sparse import lil_matrix

# footprints (m) and heights (m)
B = [  # name, footprint, height
 ('B1', Polygon([(4,3),(13,3),(13,7),(8,7),(8,12),(4,12)]), 30.0),
 ('B2', Polygon([(19,2),(25,2),(25,9),(19,9)]), 18.0),
 ('B3', Polygon([(15,15),(24,15),(24,19),(15,19)]), 40.0),
 ('B4', Polygon([(8,15),(12,15),(12,19),(8,19)]), 8.0),
]
z0, r = 15.0, 2.0
s, t = (1.0, 8.0), (27.0, 12.0)
Omega = box(0, 0, 28, 21)

# planar obstacles: buildings with h_i > z0 - r, enlarged by the square Q_r (axis frame here)
Q = box(-r, -r, r, r)
def mink(P):
    return unary_union([Polygon([(x+a, y+b) for a, b in Q.exterior.coords]) for x, y in P.exterior.coords] + [P]).convex_hull if False else P.buffer(r, join_style=2)
obs = [mink(P) for _, P, h in B if h > z0 - r]
O = unary_union(obs)
F = Omega.difference(O)
Fw = F.buffer(1e-7)

# visibility graph on obstacle vertices
pts = [s, t]
for g in getattr(O, 'geoms', [O]):
    pts += list(g.exterior.coords)[:-1]
n = len(pts)
W = lil_matrix((n, n))
for i, j in itertools.combinations(range(n), 2):
    seg = LineString([pts[i], pts[j]])
    if Fw.contains(seg):
        d = seg.length; W[i, j] = d; W[j, i] = d
dist, pred = dijkstra(W.tocsr(), indices=0, return_predecessors=True)
path = [1]
while path[-1] != 0:
    path.append(pred[path[-1]])
path = [pts[k] for k in path[::-1]]
L = dist[1]
print('planar shortest path length', round(L, 3), 'bends', path[1:-1])

fig = plt.figure(figsize=(11.5, 4.6))
ax = fig.add_subplot(1, 2, 1, projection='3d')
for name, P, h in B:
    xy = list(P.exterior.coords)[:-1]
    tall = h > z0 - r
    fc = (0.55, 0.55, 0.55, 0.55) if tall else (0.85, 0.85, 0.85, 0.45)
    faces = [[(x, y, 0) for x, y in xy], [(x, y, h) for x, y in xy]]
    for (x1, y1), (x2, y2) in zip(xy, xy[1:] + xy[:1]):
        faces.append([(x1, y1, 0), (x2, y2, 0), (x2, y2, h), (x1, y1, h)])
    ax.add_collection3d(Poly3DCollection(faces, facecolor=fc, edgecolor='k', linewidths=0.4))
    c = P.centroid
    ax.text(c.x, c.y, h + 2.5, f'{name}: $H={h:.0f}$', fontsize=7, ha='center', zorder=20,
            bbox=dict(fc='w', ec='none', alpha=0.8, pad=0.5))
pl = [(0, 0, z0), (28, 0, z0), (28, 21, z0), (0, 21, z0)]
ax.add_collection3d(Poly3DCollection([pl], facecolor=(0.3, 0.5, 0.9, 0.12), edgecolor=(0.3, 0.5, 0.9, 0.6)))
px, py = zip(*path)
ax.plot(px, py, [z0]*len(px), color='C3', lw=2)
ax.plot(px, py, [0]*len(px), color='C3', lw=1, ls='--')
for x, y in path[::max(1, len(path)-1)]:
    ax.plot([x, x], [y, y], [0, z0], color='C3', lw=0.6, ls=':')
ax.text(28, 21, z0 + 0.8, '$z=z_0$', fontsize=8, color=(0.2, 0.35, 0.8))
ax.text(s[0], s[1]-1, z0 - 4, '$(s,z_0)$', fontsize=8, zorder=20)
ax.text(t[0], t[1], z0 + 1.5, '$(t,z_0)$', fontsize=8, zorder=20)
ax.set_xlim(0, 28); ax.set_ylim(0, 21); ax.set_zlim(0, 42)
ax.set_box_aspect((28, 21, 26))
ax.view_init(elev=24, azim=-62)
ax.set_xlabel('$x$ (m)', fontsize=8); ax.set_ylabel('$y$ (m)', fontsize=8); ax.set_zlabel('$z$ (m)', fontsize=8)
ax.tick_params(labelsize=6)
ax.set_title('(a) Buildings $\\hat S_i=S_i\\times[0,H_i]$ and the flight level $z=z_0$', fontsize=9)

ax2 = fig.add_subplot(1, 2, 2)
ax2.add_patch(plt.Polygon(list(Omega.exterior.coords), fill=False, ec='k', lw=0.8))
for g in getattr(O, 'geoms', [O]):
    ax2.add_patch(plt.Polygon(list(g.exterior.coords), fc=(0.8, 0.8, 0.8), ec='k', lw=0.6))
for name, P, h in B:
    tall = h > z0 - r
    ax2.add_patch(plt.Polygon(list(P.exterior.coords), fc=(0.45, 0.45, 0.45) if tall else 'none',
                              ec='k', lw=0.6, ls='-' if tall else '--'))
    c = P.centroid; ax2.text(c.x, c.y, name, fontsize=7, ha='center', va='center',
                             color='w' if tall else 'k')
ax2.plot(px, py, color='C3', lw=2)
ax2.plot(*s, 'ko', ms=3); ax2.plot(*t, 'ko', ms=3)
ax2.text(s[0]+0.3, s[1]+0.6, '$s$', fontsize=9); ax2.text(t[0]-0.9, t[1]-1.3, '$t$', fontsize=9)
ax2.set_xlim(-0.5, 28.5); ax2.set_ylim(-0.5, 21.5); ax2.set_aspect('equal')
ax2.set_xlabel('$x$ (m)', fontsize=8); ax2.set_ylabel('$y$ (m)', fontsize=8); ax2.tick_params(labelsize=6)
ax2.set_title('(b) Map plane: footprints $S_i$, obstacles $O_j$ and $\\pi\\circ\\hat\\gamma$', fontsize=9)
fig.tight_layout()
fig.savefig('fig_flight_level.pdf', bbox_inches='tight')
fig.savefig('fig_flight_level.png', dpi=150, bbox_inches='tight')
