# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import numpy as np
from shapely.geometry import Polygon, box, Point, LineString
from shapely.ops import unary_union
from shapely import affinity
from geo import *
Om=box(0,0,20,10.5)
L1=affinity.translate(Polygon([(0,0),(4,0),(4,1),(1,1),(1,4),(0,4)]),2,2)
L2=affinity.translate(Polygon([(2.2,2.2),(6,2.2),(6,2.6),(5,2.6),(5,3.4),(6,3.4),(6,3.8),(2.2,3.8)]),2,2)
UU=Polygon([(12,2.5),(16,2.5),(16,7.5),(15,7.5),(15,3.5),(13,3.5),(13,7.5),(12,7.5)])
OBS=[L1,L2,UU]
F=Om.difference(unary_union(OBS))
cl,H,_=clusters(OBS); R=pockets(OBS,cl,H)
filled=[x for x in R if x['ngates']<=1]; kept=[x for x in R if x['ngates']>=2]
def reduced(fill):
    W=unary_union([x['poly'] for x in fill]) if fill else Polygon()
    return F.difference(W)   # remove open pocket interior; closure handled by buffer tolerance
Fstar=reduced(filled); Fnaive=reduced(R)
def ostars(fill_ids):
    out=[]
    for c,(mem,K) in enumerate(zip(cl,H)):
        keepc=[x['poly'] for i,x in enumerate(R) if x['cluster']==c and i not in fill_ids]
        out.append(K.difference(unary_union(keepc)) if keepc else K)
    return out
FILL=[i for i,x in enumerate(R) if x['ngates']<=1]
OS=ostars(FILL); ON=ostars(range(len(R)))
NOBS=np.array(sum([convex_vertices(O)[0] for O in OBS],[]))
NS=np.array(sum([convex_vertices(O)[0] for O in OS],[]))
NN=np.array(sum([convex_vertices(O)[0] for O in ON],[]))
FS=Om.difference(unary_union(OS)); FN=Om.difference(unary_union(ON))
