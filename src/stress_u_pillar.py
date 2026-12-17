# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import numpy as np, shapely, time, sys
from shapely.geometry import Point, box, Polygon
from shapely.ops import unary_union
from shapely import affinity
from scipy.spatial import cKDTree
import pipeline as P
from visgraph import build
def fix(g): return shapely.set_precision(g.buffer(0),0.01)
def setup_obs(OBS):
    U=fix(unary_union(OBS)); OBS=P.polys(U); minx,miny,maxx,maxy=U.bounds
    OMEGA=box(minx-5,miny-5,maxx+5,maxy+5)
    cl=[[i] for i in range(len(OBS))]; H=[o.convex_hull for o in OBS]; merged=True
    while merged:
        merged=False
        for a in range(len(cl)):
            for b in range(a+1,len(cl)):
                if H[a].intersects(H[b]):
                    cl[a]+=cl[b]; H[a]=unary_union([OBS[i] for i in cl[a]]).convex_hull; del cl[b]; del H[b]; merged=True; break
            if merged: break
    REG=[]
    for c,(mem,K) in enumerate(zip(cl,H)):
        R=fix(K.difference(unary_union([OBS[i] for i in mem])))
        for Q in P.polys(R):
            if Q.area<1e-3: continue
            hv=np.array(K.exterior.coords); Qb=Q.buffer(0.02); gates=[]; ge=set()
            for i in range(len(hv)-1):
                e=shapely.geometry.LineString([hv[i],hv[i+1]]); I=e.intersection(Qb)
                for p in (I.geoms if hasattr(I,'geoms') else [I]):
                    if p.geom_type=='LineString' and p.length>0.05: gates.append(p); ge.add(i)
            REG.append(dict(cluster=c,poly=Q,ngates=len(gates),nedges=len(ge),gates=gates))
    return dict(OBS=OBS,cl=cl,H=H,REG=REG,OMEGA=OMEGA)
def pinchfree(polysl):
    from shapely.geometry import LineString
    for o in polysl:
        for p in P.polys(o):
            R=[p.exterior,*p.interiors]
            if not all(LineString(x.coords).is_simple for x in R): return False
            if any(R[i].distance(R[j])<1e-6 for i in range(len(R)) for j in range(i+1,len(R))): return False
    return True
def checkA(D):
    if not pinchfree(D['OBS']) or not pinchfree(P.star(D)): return False
    for c,K in enumerate(D['H']):
        R=[x for x in D['REG'] if x['cluster']==c]
        for a in range(len(R)):
            for b in range(a+1,len(R)):
                I=R[a]['poly'].intersection(R[b]['poly'])
                if not I.is_empty and not K.exterior.buffer(0.05).contains(I): return False
            t=R[a]['poly'].intersection(K.exterior.buffer(0.02))
            if not t.is_empty:
                rest=t.difference(unary_union(R[a]['gates']).buffer(0.5)) if R[a]['gates'] else t
                if not rest.is_empty and rest.area>1e-6: return False
    return True
def randobs(rng):
    """U-shaped buildings with pillars flush with the opening, so that pockets have several gates on ONE hull edge"""
    out=[]
    x0=0.0
    for u in range(rng.integers(1,3)):
        W=float(rng.integers(12,21)); H=float(rng.integers(6,11)); y0=float(rng.integers(0,4))
        Ub=box(x0,y0,x0+W,y0+H).difference(box(x0+1,y0+1,x0+W-1,y0+H+1))
        out.append(Ub)
        # pillars flush with the top edge y0+H
        xs=sorted(rng.choice(np.arange(x0+3,x0+W-4,2.5),size=rng.integers(1,3),replace=False))
        for xp in xs:
            w=float(rng.choice([1.0,1.5,2.0])); h=float(rng.integers(2,int(H)-2))
            if rng.random()<0.35 and w>=1.5:   # cup-shaped pillar: nested pocket with a gate on the same edge
                cup=box(xp,y0+H-h,xp+w+1.0,y0+H).difference(box(xp+0.5,y0+H-h+0.5,xp+w+0.5,y0+H+1))
                out.append(cup)
            else:
                out.append(box(xp,y0+H-h,xp+w,y0+H))
        x0+=W+float(rng.integers(3,7))
    for k in range(rng.integers(1,4)):   # a few free-standing rectangles
        cx=rng.uniform(-5,x0+5); cy=rng.uniform(-8,-3) if rng.random()<0.5 else rng.uniform(14,18)
        out.append(box(cx,cy,cx+rng.uniform(2,6),cy+rng.uniform(1.5,4)))
    return [p for p in P.polys(fix(unary_union(out))) if p.area>0.5]
rng=np.random.default_rng(11); stats=dict(scenes=0,skippedA=0,queries=0,special=0,multi_gate=0,multi_edge=0,same_edge=0,bad=0); maxdiff=0
t0=time.time()
NSCENES=int(sys.argv[1]) if len(sys.argv)>1 else 150
while stats['scenes']<NSCENES:
    D=setup_obs(randobs(rng))
    if not checkA(D): stats['skippedA']+=1; continue
    stats['scenes']+=1; stats['multi_gate']+=sum(x['ngates']>=2 for x in D['REG']); stats['multi_edge']+=sum(x['nedges']>=2 for x in D['REG']); stats['same_edge']+=sum(x['ngates']>=2 and x['nedges']==1 for x in D['REG'])
    Fall=fix(D['OMEGA'].difference(unary_union(D['OBS']))); F=max(P.polys(Fall),key=lambda g:g.area)
    Gf=build(F,'all',False)
    Fs=P.main_free(D,P.star(D)); Gh=build(Fs,'convex',True)
    filled=[x for x in D['REG'] if x['nedges']==1]; enclosed=[x for x in D['REG'] if x['nedges']==0]
    # bias half of the samples into pockets
    inner=F.buffer(-0.05); bx=F.bounds; pts=[]
    pk=unary_union([x['poly'] for x in filled]) if filled else None
    while len(pts)<40:
        q=Point(rng.uniform(bx[0],bx[2]),rng.uniform(bx[1],bx[3]))
        if not inner.contains(q): continue
        if pk is not None and len(pts)%2==0 and not pk.contains(q) and rng.random()<0.8: continue
        pts.append((q.x,q.y))
    pts=np.array(pts)
    for i in range(20):
        s,t=pts[2*i],pts[2*i+1]; stats['queries']+=1
        Lref=P.solve(Gf['P'],Gf['I'],Gf['J'],Gf['fb'],s,t)
        ks=sorted({k for k,x in enumerate(filled) for p in (s,t) if x['poly'].contains(Point(p))})
        if any(x['poly'].contains(Point(p)) for x in enclosed for p in (s,t)): Lh=np.inf
        elif not ks: Lh=P.solve(Gh['P'],Gh['I'],Gh['J'],Gh['fb'],s,t)
        else:
            # Theorem 3: main graph E* (pruned) + per-pocket nodes N_Q incl. border nodes, unpruned edges in F*∪W_Q
            stats['special']+=1; n0=len(Gh['P']); Ps=[Gh['P']]; I=[Gh['I']]; J=[Gh['J']]; off=n0
            Fq_all=P.main_free(D,P.star(D,unfill={id(filled[k]) for k in ks})); fball=shapely.set_precision(Fq_all,0.0).buffer(0.02,join_style='mitre'); shapely.prepare(fball)
            newidx=[]
            for k in ks:
                Fq=P.main_free(D,P.star(D,unfill={id(filled[k])})); Qc=filled[k]['poly'].buffer(0.05)
                cc=P.convex_corners(Fq); cc=cc[shapely.contains_xy(Qc,cc[:,0],cc[:,1])] if len(cc) else cc
                if len(cc): d,_=cKDTree(Gh['P']).query(cc); cc=cc[d>1e-4]
                border=np.nonzero(shapely.contains_xy(Qc,Gh['P'][:,0],Gh['P'][:,1]))[0]
                m=len(cc); allP=np.vstack([Gh['P'],cc]); src=np.r_[np.arange(n0,n0+m),border]
                a=np.repeat(src,n0+m); b=np.tile(np.arange(n0+m),len(src)); keep=a!=b; a,b=a[keep],b[keep]
                fb=shapely.set_precision(Fq,0.0).buffer(0.02,join_style='mitre'); shapely.prepare(fb)
                v=shapely.contains(fb,shapely.linestrings(np.stack([allP[a],allP[b]],1))) if len(a) else np.zeros(0,bool)
                a,b=a[v],b[v]; a=np.where(a>=n0,a-n0+off,a); b=np.where(b>=n0,b-n0+off,b)
                Ps.append(cc); I.append(a); J.append(b); newidx.append(np.arange(off,off+m)); off+=m
            Pall=np.vstack(Ps); I=np.concatenate(I); J=np.concatenate(J)
            if len(ks)==2 and len(newidx[0]) and len(newidx[1]):
                a=np.repeat(newidx[0],len(newidx[1])); b=np.tile(newidx[1],len(newidx[0]))
                v=shapely.contains(fball,shapely.linestrings(np.stack([Pall[a],Pall[b]],1))); I=np.r_[I,a[v]]; J=np.r_[J,b[v]]
            Lh=P.solve(Pall,I,J,fball,s,t)
        if np.isfinite(Lref)!=np.isfinite(Lh) or (np.isfinite(Lref) and abs(Lref-Lh)>1e-3):
            stats['bad']+=1; print('MISMATCH',stats['scenes'],i,Lref,Lh,ks, 'recomputed', P.solve(Gh['P'],Gh['I'],Gh['J'],Gh['fb'],s,t), 'fresh', (lambda G: P.solve(G['P'],G['I'],G['J'],G['fb'],s,t))(build(Fs,'convex',True))); import pickle; pickle.dump(dict(D=D,s=s,t=t,Lref=Lref,Lh=Lh,F=F,Fs=Fs),open(f'mm_{stats["scenes"]}_{i}.pkl','wb'))
        elif np.isfinite(Lref): maxdiff=max(maxdiff,abs(Lref-Lh))
print(stats,'maxdiff',maxdiff,'time',round(time.time()-t0))
