# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import numpy as np, shapely, time
from shapely.geometry import Point, Polygon
from shapely.geometry.polygon import orient
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
MPP=50/67.0
def side(base,dirv,q):
    w=q-base; cr=dirv[:,0]*w[:,1]-dirv[:,1]*w[:,0]
    tol=1e-7*np.linalg.norm(dirv,axis=1)*np.linalg.norm(w,axis=1)
    return np.where(np.abs(cr)<=tol,0.0,np.sign(cr))
def build(free, mode='convex', prune=True, exterior=False):
    """free: Polygon (Omega minus obstacles). Nodes: vertices of the hole rings (obstacle boundaries)."""
    t0=time.perf_counter()
    F=orient(free,1.0); P=[];A=[];D=[]
    for ring in ([F.exterior] if exterior else [])+list(F.interiors):   # obstacle boundaries (exterior ring only for a region enclosed by an obstacle)
        c=np.array(ring.coords)[:-1]; n=len(c)
        for i in range(n):
            a,b,d=c[i-1],c[i],c[(i+1)%n]
            cr=(b[0]-a[0])*(d[1]-b[1])-(b[1]-a[1])*(d[0]-b[0])
            if mode=='all' or cr<-1e-9: P.append(b);A.append(a);D.append(d)
    P,A,D=map(np.array,(P,A,D)); I,J=np.triu_indices(len(P),1); v=P[J]-P[I]
    if prune:
        keep=(side(P[I],v,A[I])*side(P[I],v,D[I])>=0)&(side(P[J],v,A[J])*side(P[J],v,D[J])>=0); I,J=I[keep],J[keep]
    fb=shapely.set_precision(free,0.0).buffer(0.02,join_style='mitre'); shapely.prepare(fb)
    vis=np.zeros(len(I),bool)
    for k in range(0,len(I),200000):
        sl=slice(k,k+200000); vis[sl]=shapely.contains(fb,shapely.linestrings(np.stack([P[I[sl]],P[J[sl]]],1)))
    g=dict(free=free,fb=fb,P=P,I=I[vis],J=J[vis]); g['t_build']=time.perf_counter()-t0
    return g
def query(g,S_,T_):
    t0=time.perf_counter()
    P=g['P']; n=len(P); m=len(S_); allp=np.vstack([P,S_,T_]); N=len(allp)
    inside=np.array([g['fb'].contains(Point(p)) for p in np.vstack([S_,T_])])
    qi=np.repeat(np.arange(n,n+2*m),n); ni=np.tile(np.arange(n),2*m)
    vis=shapely.contains(g['fb'],shapely.linestrings(np.stack([allp[qi],allp[ni]],1)))&np.repeat(inside,n); qi,ni=qi[vis],ni[vis]
    dv=shapely.contains(g['fb'],shapely.linestrings(np.stack([S_,T_],1)))&inside[:m]&inside[m:]
    w0=np.linalg.norm(P[g['J']]-P[g['I']],axis=1); w1=np.linalg.norm(allp[qi]-allp[ni],axis=1)
    M=coo_matrix((np.r_[w0,w0,w1,w1],(np.r_[g['I'],g['J'],qi,ni],np.r_[g['J'],g['I'],ni,qi])),shape=(N,N)).tocsr()
    d,pred=dijkstra(M,directed=False,indices=np.arange(n,n+m),return_predecessors=True)
    L=[];paths=[]
    for a in range(m):
        if dv[a]: L.append(np.linalg.norm(S_[a]-T_[a])); paths.append(np.array([S_[a],T_[a]])); continue
        tg=n+m+a; L.append(d[a,tg])
        if not np.isfinite(d[a,tg]): paths.append(None); continue
        seq=[tg]
        while seq[-1]!=n+a: seq.append(pred[a,seq[-1]])
        paths.append(allp[seq[::-1]])
    return np.array(L)*MPP, paths, time.perf_counter()-t0
