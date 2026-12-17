# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import sys, numpy as np
from geo import *
from shapely.geometry import Polygon
from shapely.validation import make_valid
rng=np.random.default_rng(3); tested=0; bad=[]
while tested<1500:
    k=rng.integers(6,16); ang=np.sort(rng.uniform(0,2*np.pi,k)); rad=rng.uniform(0.3,1.0,k)
    if rng.random()<0.5:   # comb / spiral-like: random walk polygon via buffer of polyline
        pts=np.cumsum(rng.normal(0,1,(k,2)),0); from shapely.geometry import LineString
        P=LineString(pts).buffer(0.25,cap_style=2,join_style=2)
        if P.geom_type!='Polygon' or len(P.interiors): continue
    else:
        P=Polygon(np.c_[rad*np.cos(ang),rad*np.sin(ang)])
    if not P.is_valid or P.area<1e-3: continue
    P=Polygon(np.round(np.asarray(P.exterior.coords),4))
    if not P.is_valid: continue
    cl,H,_=clusters([P]); R=pockets([P],cl,H); tested+=1
    for x in R:
        if x['ngates']>=2: bad.append((x['ngates'],np.asarray(P.exterior.coords).round(3).tolist())); break
print('tested',tested,'pockets with >=2 gates:',len(bad))
if bad: print(bad[0][0], bad[0][1][:12])
