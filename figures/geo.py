# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import numpy as np, shapely
from shapely.geometry import Polygon, Point, LineString, box
from shapely.ops import unary_union
from shapely.geometry.polygon import orient
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
def polys(g): return [] if g.is_empty else ([g] if g.geom_type=='Polygon' else [x for x in g.geoms if x.geom_type=='Polygon'])
def clusters(OBS):
    cl=[[i] for i in range(len(OBS))]; H=[o.convex_hull for o in OBS]; hist=[]; merged=True
    while merged:
        merged=False
        for a in range(len(cl)):
            for b in range(a+1,len(cl)):
                if H[a].intersects(H[b]):
                    hist.append((list(cl[a]),list(cl[b])))
                    cl[a]=cl[a]+cl[b]; H[a]=unary_union([OBS[i] for i in cl[a]]).convex_hull; del cl[b]; del H[b]; merged=True; break
            if merged: break
    return cl,H,hist
def pockets(OBS,cl,H):
    REG=[]
    for c,(mem,K) in enumerate(zip(cl,H)):
        R=K.difference(unary_union([OBS[i] for i in mem]))
        for Q in polys(R):
            if Q.area<1e-9: continue
            hv=np.array(K.exterior.coords); gates=[]
            for i in range(len(hv)-1):
                e=LineString([hv[i],hv[i+1]]); I=e.intersection(Q.buffer(1e-7))
                for p in (I.geoms if hasattr(I,'geoms') else [I]):
                    if p.geom_type=='LineString' and p.length>1e-5: gates.append(LineString(np.round(np.array(p.coords),5)))
            REG.append(dict(cluster=c,poly=Q,gates=gates,ngates=len(gates)))
    return REG
def convex_vertices(O):
    out=[];refl=[]
    for p in polys(O):
        p=orient(p,1.0)
        for ring in [p.exterior,*p.interiors]:
            c=np.array(ring.coords)[:-1]; n=len(c)
            for i in range(n):
                a,b,d=c[i-1],c[i],c[(i+1)%n]; cr=(b[0]-a[0])*(d[1]-b[1])-(b[1]-a[1])*(d[0]-b[0])
                (out if cr>1e-9 else refl if cr<-1e-9 else []).append(tuple(b))
    return out,refl
def visibility_polygon(p,F,segs):
    p=np.asarray(p,float); angs=[]
    for a,b in segs:
        for v in (a,b):
            th=np.arctan2(v[1]-p[1],v[0]-p[0]); angs+= [th-1e-5,th,th+1e-5]
    angs=np.sort(np.mod(angs,2*np.pi)); pts=[]
    A=np.array([s[0] for s in segs]); B=np.array([s[1] for s in segs])
    for th in angs:
        d=np.array([np.cos(th),np.sin(th)]); e=B-A
        den=d[0]*e[:,1]-d[1]*e[:,0]; ok=np.abs(den)>1e-14
        w=A-p; t=(w[:,0]*e[:,1]-w[:,1]*e[:,0]); u=(w[:,0]*d[1]-w[:,1]*d[0])
        t=np.where(ok,t/np.where(ok,den,1),np.inf); u=np.where(ok,u/np.where(ok,den,1),-1)
        m=(t>1e-12)&(u>=-1e-12)&(u<=1+1e-12); tt=t[m].min(); pts.append(p+tt*d)
    return Polygon(pts).buffer(0)
def segments(F):
    segs=[]
    for p in polys(F):
        for ring in [p.exterior,*p.interiors]:
            c=np.array(ring.coords)
            segs+=[(c[i],c[i+1]) for i in range(len(c)-1)]
    return segs
def shortest(F,nodes,s,t):
    fb=F.buffer(1e-7,join_style='mitre'); P=np.vstack([nodes,s,t]); n=len(P)
    I,J=np.triu_indices(n,1); L=shapely.linestrings(np.stack([P[I],P[J]],1)); v=shapely.contains(fb,L)
    I,J=I[v],J[v]; w=np.linalg.norm(P[I]-P[J],axis=1)
    M=coo_matrix((np.r_[w,w],(np.r_[I,J],np.r_[J,I])),shape=(n,n)).tocsr()
    d,pr=dijkstra(M,directed=False,indices=n-2,return_predecessors=True); seq=[n-1]
    while seq[-1]!=n-2: seq.append(pr[seq[-1]])
    return P[seq[::-1]],d[n-1],(P[I],P[J])
