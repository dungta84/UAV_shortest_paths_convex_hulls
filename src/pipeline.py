# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import pickle, numpy as np, shapely, shapely.geometry, time, json, sys
from shapely.geometry import Polygon, box, Point
from shapely.ops import unary_union
from shapely import affinity
from shapely.geometry.polygon import orient
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]; RESULTS=ROOT/'results'; RESULTS.mkdir(exist_ok=True)
from minkowski import mink
from visgraph import build, MPP
def load_buildings(path=ROOT/'data'/'building_outlines_govap.json'):
    """Building outlines S_i (pixel coordinates) and the angle of their dominant edge."""
    J=json.load(open(path))
    return [dict(theta=b['theta_deg'],models=dict(S=Polygon(b['exterior'],b['interiors']))) for b in J['buildings']]
res=load_buildings()
ROI=Polygon([(268,12),(1012,12),(1012,805),(804.7,805),(268,574.2)])
def use_dataset(path):
    """Switch to another data set in the format of data/building_outlines_govap.json.
    Its field `roi` (if present) is the region in which query points are sampled."""
    global res, ROI
    res=load_buildings(path); J=json.load(open(path))
    roi=J.get('roi', J.get('region_of_interest_px'))
    ROI=Polygon(roi) if roi else unary_union([b['models']['S'] for b in res]).convex_hull
    return len(res)
def polys(g): return [] if g.is_empty else ([g] if g.geom_type=='Polygon' else [x for x in g.geoms if x.geom_type=='Polygon'])
def fix(g): return shapely.set_precision(g.buffer(0),0.01)
def inflate(r_m):
    r=r_m/MPP; out=[]
    for x in res:
        S=x['models']['S']; th=np.deg2rad(x['theta']); c=S.centroid
        loc=affinity.rotate(affinity.translate(S,-c.x,-c.y),-th,origin=(0,0),use_radians=True)
        I=mink(loc,[(-r,-r),(r,-r),(r,r),(-r,r)])
        out.append(affinity.translate(affinity.rotate(I,th,origin=(0,0),use_radians=True),c.x,c.y))
    return out
def setup(r_m):
    U=fix(unary_union(inflate(r_m))); OBS=polys(U)
    minx,miny,maxx,maxy=U.bounds; OMEGA=box(minx-25,miny-25,maxx+25,maxy+25)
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
        for Q in polys(R):
            if Q.area<1e-3: continue
            hv=np.array(K.exterior.coords); Qb=Q.buffer(0.02); gates=[]; gedges=set()
            for i in range(len(hv)-1):   # gates are taken edge by edge, so a gate never bends at a hull vertex
                e=shapely.geometry.LineString([hv[i],hv[i+1]]); I=e.intersection(Qb)
                for p in (I.geoms if hasattr(I,'geoms') else [I]):
                    if p.geom_type=='LineString' and p.length>0.05: gates.append(p); gedges.add(i)
            # nedges = mu(Q): number of hull edges that carry a gate; pockets with nedges<=1 are filled (Theorem 1)
            REG.append(dict(cluster=c,poly=Q,ngates=len(gates),nedges=len(gedges),gates=gates))
    return dict(OBS=OBS,cl=cl,H=H,REG=REG,OMEGA=OMEGA)
def star(D,unfill=()):
    out=[]
    for c,(mem,K) in enumerate(zip(D['cl'],D['H'])):
        keep=[r['poly'] for r in D['REG'] if r['cluster']==c and (r['nedges']>=2 or id(r) in unfill)]
        out.append(fix(K.difference(unary_union(keep))) if keep else K)
    return out
def main_free(D,obs): return max(polys(fix(D['OMEGA'].difference(unary_union(obs)))),key=lambda g:g.area)
def convex_corners(free):
    F=orient(free,1.0); out=[]
    for ring in F.interiors:
        c=np.array(ring.coords)[:-1]; n=len(c)
        for i in range(n):
            a,b,d=c[i-1],c[i],c[(i+1)%n]
            if (b[0]-a[0])*(d[1]-b[1])-(b[1]-a[1])*(d[0]-b[0])<-1e-9: out.append(b)
    return np.array(out).reshape(-1,2)
def solve(nodes,I,J,fb,s,t):
    if not (fb.contains(Point(s)) and fb.contains(Point(t))): return np.inf
    if fb.contains(shapely.linestrings([s,t])): return np.linalg.norm(s-t)*MPP
    n=len(nodes); allp=np.vstack([nodes,s,t])
    qi=np.repeat([n,n+1],n); ni=np.tile(np.arange(n),2)
    v=shapely.contains(fb,shapely.linestrings(np.stack([allp[qi],allp[ni]],1))); qi,ni=qi[v],ni[v]
    e=np.unique(np.sort(np.stack([np.r_[I,qi],np.r_[J,ni]],1),axis=1),axis=0)
    w=np.linalg.norm(allp[e[:,0]]-allp[e[:,1]],axis=1)
    M=coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(n+2,n+2)).tocsr()
    return dijkstra(M,directed=False,indices=n)[n+1]*MPP
def run_case(r_m,seed,npairs=300,with_full=True):
    D=setup(r_m); OBS=D['OBS']
    Fall=fix(D['OMEGA'].difference(unary_union(OBS)))
    F=max(polys(Fall),key=lambda g:g.area)
    t0=time.perf_counter(); Fs=main_free(D,star(D)); t_reduce=time.perf_counter()-t0
    rng=np.random.default_rng(seed); region=Fall.intersection(ROI); inner=region.buffer(-0.5); bx=region.bounds; pts=[]
    while len(pts)<2*npairs:
        q=Point(rng.uniform(bx[0],bx[2]),rng.uniform(bx[1],bx[3]))
        if inner.contains(q): pts.append((q.x,q.y))
    pts=np.array(pts); S_,T_=pts[:npairs],pts[npairs:]
    out=dict(r_m=r_m,seed=seed,n_obstacles=len(OBS),n_vertices=int(sum(len(o.exterior.coords)-1+sum(len(h.coords)-1 for h in o.interiors) for o in OBS)),
             n_clusters=len(D['cl']),max_cluster=max(len(m) for m in D['cl']),
             regions={str(k):sum(1 for x in D['REG'] if min(x['ngates'],2)==k) for k in (0,1,2)},
             filled_area_m2=sum(x['poly'].area for x in D['REG'] if x['nedges']<=1)*MPP**2,
             through_area_m2=sum(x['poly'].area for x in D['REG'] if x['nedges']>=2)*MPP**2, t_reduce=t_reduce)
    G={}
    for name,free,mode,prune in ((('full',F,'all',False),) if with_full else ())+(('convex',F,'convex',True),('hull',Fs,'convex',True)):
        G[name]=build(free,mode,prune)
    # pocket augmentation for the hull graph
    filled=[x for x in D['REG'] if x['nedges']==1]; enclosed=[x for x in D['REG'] if x['nedges']==0]
    g=G['hull']; n0=len(g['P']); AUG={}; t0=time.perf_counter()
    for k,x in enumerate(filled):
        Fq=main_free(D,star(D,unfill={id(x)})); Qc=x['poly'].buffer(0.05); shapely.prepare(Qc)
        cc=convex_corners(Fq); cc=cc[shapely.contains_xy(Qc,cc[:,0],cc[:,1])] if len(cc) else cc
        from scipy.spatial import cKDTree
        if len(cc):
            d,_=cKDTree(g['P']).query(cc); cc=cc[d>1e-4]
        border=np.nonzero(shapely.contains_xy(Qc,g['P'][:,0],g['P'][:,1]))[0]
        m=len(cc); allP=np.vstack([g['P'],cc]); src=np.r_[np.arange(n0,n0+m),border]
        I=np.repeat(src,n0+m); J=np.tile(np.arange(n0+m),len(src)); keep=I!=J; I,J=I[keep],J[keep]
        fb=shapely.set_precision(Fq,0.0).buffer(0.02,join_style='mitre'); shapely.prepare(fb)
        vis=shapely.contains(fb,shapely.linestrings(np.stack([allP[I],allP[J]],1))) if len(I) else np.zeros(0,bool)
        AUG[k]=dict(P=cc,I=I[vis],J=J[vis],fb=fb,poly=x['poly'])
    t_aug=time.perf_counter()-t0
    def loc(p):
        q=Point(p)
        if any(x['poly'].contains(q) for x in enclosed): return 'enc'
        for k,x in enumerate(filled):
            if x['poly'].contains(q): return k
        return None
    L={n:np.zeros(npairs) for n in G}; T={n:0.0 for n in G}
    for n in G:
        if n=='hull': continue
        t0=time.perf_counter()
        for i in range(npairs): L[n][i]=solve(G[n]['P'],G[n]['I'],G[n]['J'],G[n]['fb'],S_[i],T_[i])
        T[n]=time.perf_counter()-t0
    t0=time.perf_counter(); nspecial=0
    for i in range(npairs):
        ks=[loc(S_[i]),loc(T_[i])]
        if 'enc' in ks:   # Theorem 3(i): a pocket without gates is a union of components of F
            Qe=[x['poly'] for x in enclosed if x['poly'].contains(Point(S_[i])) and x['poly'].contains(Point(T_[i]))]
            if Qe:
                ge=build(Qe[0],'convex',True,exterior=True); L['hull'][i]=solve(ge['P'],ge['I'],ge['J'],ge['fb'],S_[i],T_[i])
            else: L['hull'][i]=np.inf
            continue
        ks=sorted({k for k in ks if k is not None})
        if not ks: L['hull'][i]=solve(g['P'],g['I'],g['J'],g['fb'],S_[i],T_[i]); continue
        nspecial+=1
        if len(ks)==1: fb=AUG[ks[0]]['fb']
        else:
            Fq=main_free(D,star(D,unfill={id(filled[k]) for k in ks})); fb=shapely.set_precision(Fq,0.0).buffer(0.02,join_style='mitre'); shapely.prepare(fb)
        Ps=[g['P']]; I=[g['I']]; J=[g['J']]; off=n0
        for k in ks:
            a=AUG[k]; m=len(a['P'])
            Ps.append(a['P']); I.append(np.where(a['I']>=n0,a['I']-n0+off,a['I'])); J.append(np.where(a['J']>=n0,a['J']-n0+off,a['J'])); off+=m
        P=np.vstack(Ps); I=np.concatenate(I); J=np.concatenate(J)
        if len(ks)==2 and len(AUG[ks[0]]['P']) and len(AUG[ks[1]]['P']):
            m1=len(AUG[ks[0]]['P']); m2=len(AUG[ks[1]]['P'])
            a_=np.repeat(np.arange(n0,n0+m1),m2); b_=np.tile(np.arange(n0+m1,n0+m1+m2),m1)
            v=shapely.contains(fb,shapely.linestrings(np.stack([P[a_],P[b_]],1))); I=np.r_[I,a_[v]]; J=np.r_[J,b_[v]]
        # nodes of the second pocket may also need edges in the joint geometry: re-test all aug-node edges when two pockets
        L['hull'][i]=solve(P,I,J,fb,S_[i],T_[i])
    T['hull']=time.perf_counter()-t0
    ref='full' if with_full else 'convex'
    for n in G:
        out[n]=dict(nodes=int(len(G[n]['P'])),edges=int(len(G[n]['I'])),build_s=G[n]['t_build'],query_s=T[n])
        a,b=L[n],L[ref]; fa,fb_=np.isfinite(a),np.isfinite(b)
        out[n]['same_feasibility']=bool((fa==fb_).all()); out[n]['max_abs_diff_m']=float(np.max(np.abs(a[fa&fb_]-b[fa&fb_])))
    out['hull']['aug_nodes']=int(sum(len(a['P']) for a in AUG.values())); out['hull']['aug_edges']=int(sum(len(a['I']) for a in AUG.values())); out['hull']['aug_s']=t_aug
    out['special_queries']=nspecial; out['infeasible']=int((~np.isfinite(L[ref])).sum()); out['median_L_m']=float(np.median(L[ref][np.isfinite(L[ref])]))
    return out,dict(D=D,F=F,Fs=Fs,G={n:dict(P=G[n]['P'],I=G[n]['I'],J=G[n]['J']) for n in G},S=S_,T=T_,L=L)
if __name__=='__main__':
    allout=[]
    for r_m in (2.0,3.0,5.0):
        for seed in (1,2):
            o,data=run_case(r_m,seed)
            allout.append(o); print(json.dumps({k:(round(v,3) if isinstance(v,float) else v) for k,v in o.items()}))
            if r_m==3.0 and seed==1: pickle.dump(data,open(RESULTS/'case_r3.pkl','wb'))
    json.dump(allout,open(RESULTS/'cases.json','w'),indent=1)
