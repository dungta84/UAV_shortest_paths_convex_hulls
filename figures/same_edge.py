# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import sys, numpy as np
from geo import *
from shapely.geometry import Polygon, box, Point, LineString
from shapely.ops import unary_union
# U-shaped base + a pillar touching the top hull edge: one pocket, two gates on the SAME edge
A=Polygon([(0,0),(10,0),(10,4),(9,4),(9,1),(1,1),(1,4),(0,4)])
P=box(4.5,2.5,5.5,4.0)
Om=box(-6,-6,16,10)
OBS=[A,P]; F=Om.difference(unary_union(OBS))
cl,H,_=clusters(OBS); R=pockets(OBS,cl,H)
print('clusters',cl,'pockets',[(x['ngates'],[list(map(tuple,np.round(g.coords,2))) for g in x['gates']]) for x in R])
Q=R[0]['poly']; Ff=F.difference(Q)   # fill the two-gate pocket
V=lambda G: np.array(sum([[tuple(c) for c in np.asarray(p.exterior.coords)[:-1]]+[tuple(c) for r in p.interiors for c in np.asarray(r.coords)[:-1]] for p in polys(G)],[]))
VF=V(Om.difference(unary_union(OBS))); VFf=V(Ff)
rng=np.random.default_rng(0); worst=0; n=0; K=H[0]
while n<3000:
    s,t=rng.uniform([-5.5,-5.5],[15.5,9.5],(2,2))
    if K.buffer(1e-9).contains(Point(s)) or K.buffer(1e-9).contains(Point(t)): continue
    if not (F.contains(Point(s)) and F.contains(Point(t))): continue
    _,L1,_=shortest(F,VF,s,t); _,L2,_=shortest(Ff,VFf,s,t); worst=max(worst,abs(L1-L2)); n+=1
print('queries',n,'max |d_F - d_filled| =',worst)
