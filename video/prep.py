# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import sys, pickle, numpy as np, shapely
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from pipeline import setup, star, main_free, polys, fix
from visgraph import build, query, MPP
from shapely.geometry import Point, LineString
from shapely.ops import unary_union
D=setup(3.0); OBS=D['OBS']
F=max(polys(fix(D['OMEGA'].difference(unary_union(OBS)))),key=lambda g:g.area)
Fs=main_free(D,star(D)); OSTAR=star(D)
Fn=main_free(D,[K for K in D['H']])
gF=build(F,'convex',True); gS=build(Fs,'convex',True); gA=build(F,'all',False); gN=build(Fn,'convex',True)
print('obs',len(OBS),'verts',sum(len(p.exterior.coords)-1+sum(len(r.coords)-1 for r in p.interiors) for p in OBS),'clusters',len(D['cl']))
print('pockets', [sum(1 for r in D['REG'] if (r['ngates']==k if k<2 else r['ngates']>=2)) for k in (0,1,2)])
print('full all',len(gA['P']),len(gA['I']),'convex',len(gF['P']),len(gF['I']),'reduced',len(gS['P']),len(gS['I']))
kept=[r['poly'] for r in D['REG'] if r['nedges']>=2]; KU=unary_union(kept).buffer(-0.5)
filledU=unary_union([r['poly'] for r in D['REG'] if r['nedges']<=1]); HU=unary_union(D['H'])
rng=np.random.default_rng(7); bx=F.bounds; cand=[]
while len(cand)<600:
    p=rng.uniform(bx[:2],bx[2:],(2,2))
    if all(Fs.contains(Point(q)) and not HU.contains(Point(q)) for q in p): cand.append(p)
S_=np.array([c[0] for c in cand]); T_=np.array([c[1] for c in cand])
L,paths,_=query(gS,S_,T_); LF,_,_=query(gF,S_,T_); LN,_,_=query(gN,S_,T_)
best=[]
for a in range(len(cand)):
    if paths[a] is None or not np.isfinite(LF[a]): continue
    th=LineString(paths[a]).intersection(KU).length*MPP
    if th>15 and abs(L[a]-LF[a])<1e-3: best.append((min(LN[a]-L[a],200)*0.5+th+0.2*L[a],a,L[a],LF[a],LN[a],th))
best.sort(reverse=True)
for b in best[:6]: print(np.round(b,2), S_[b[1]].round(1), T_[b[1]].round(1))
pickle.dump(dict(D=D,F=F,Fs=Fs,Fn=Fn,OSTAR=OSTAR,cand=(S_,T_),best=best),open('prep.pkl','wb'))
