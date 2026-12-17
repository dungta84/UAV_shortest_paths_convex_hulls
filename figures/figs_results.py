# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Figures illustrating the propositions, lemmas and theorems (Sections 2-4).
Every quantity quoted in a caption is computed here and stored in results_figs.json."""
import numpy as np, matplotlib, json, shapely
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Wedge, Circle
from matplotlib.path import Path
from matplotlib.collections import LineCollection
from shapely.geometry import Polygon, Point, box, LineString
from shapely.ops import unary_union
from shapely.geometry.polygon import orient
from geo import *
plt.rcParams.update({'mathtext.fontset':'cm','font.family':'serif','font.size':8,'axes.linewidth':0.6,'pdf.fonttype':42,'hatch.linewidth':0.5})
OBSC='0.55'; OUT={}
def add(ax,g,**kw):
    for p in polys(g):
        v=[];c=[]
        for ring in [p.exterior,*p.interiors]:
            a=np.asarray(ring.coords); v+=list(a); c+=[Path.MOVETO]+[Path.LINETO]*(len(a)-2)+[Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(v,c),**kw))
def frame(ax,b,pad=0.3):
    ax.set_xlim(b[0]-pad,b[2]+pad); ax.set_ylim(b[1]-pad,b[3]+pad); ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
def lab(ax,x,y,t,**kw):
    kw.setdefault('fontsize',8); ax.text(x,y,t,ha='center',va='center',**kw)
def line(ax,pts,*a,**kw):
    pts=np.asarray(pts); ax.plot(pts[:,0],pts[:,1],*a,**kw)
def all_vertices(OBS):
    V=[]
    for O in OBS:
        for p in polys(O):
            for r in [p.exterior,*p.interiors]: V+=list(np.asarray(r.coords)[:-1])
    return np.array(V)
def ring_neighbours(OBS):
    """map vertex -> (prev,next) along its boundary curve"""
    nb={}
    for O in OBS:
        for p in polys(O):
            for r in [p.exterior,*p.interiors]:
                c=np.asarray(r.coords)[:-1]; n=len(c)
                for i in range(n): nb[tuple(np.round(c[i],9))]=(c[i-1],c[(i+1)%n])
    return nb
def tangent_ok(p,q,nb):
    """Lemma 1(b) at p for the line pq: neighbours of p not strictly on opposite sides"""
    key=tuple(np.round(p,9))
    if key not in nb: return True
    a,b=nb[key]; d=q-p
    ca=d[0]*(a[1]-p[1])-d[1]*(a[0]-p[0]); cb=d[0]*(b[1]-p[1])-d[1]*(b[0]-p[0])
    return not (ca*cb< -1e-12)
def graph(F,nodes,s,t,nb=None):
    """visibility graph on nodes+{s,t}; optional tangency filter between nodes; returns path,len,edges"""
    fb=F.buffer(1e-7,join_style='mitre'); P=np.vstack([nodes,s,t]); n=len(P)
    I,J=np.triu_indices(n,1); L=shapely.linestrings(np.stack([P[I],P[J]],1)); v=shapely.contains(fb,L)
    I,J=I[v],J[v]
    if nb is not None:
        keep=np.array([ (i>=n-2 or j>=n-2) or (tangent_ok(P[i],P[j],nb) and tangent_ok(P[j],P[i],nb)) for i,j in zip(I,J)],bool)
        I,J=I[keep],J[keep]
    w=np.linalg.norm(P[I]-P[J],axis=1)
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import dijkstra
    M=coo_matrix((np.r_[w,w],(np.r_[I,J],np.r_[J,I])),shape=(n,n)).tocsr()
    d,pr=dijkstra(M,directed=False,indices=n-2,return_predecessors=True)
    if not np.isfinite(d[n-1]): return None,np.inf,(P[I],P[J])
    seq=[n-1]
    while seq[-1]!=n-2: seq.append(pr[seq[-1]])
    return P[seq[::-1]],float(d[n-1]),(P[I],P[J])
def edges_between(F,A,B,nbA=None):
    fb=F.buffer(1e-7,join_style='mitre'); E=[]
    for i,a in enumerate(A):
        for j,b in enumerate(B):
            if np.allclose(a,b): continue
            if fb.contains(LineString([a,b])): E.append((a,b))
    return E

# =====================================================================
# Figure R1: Proposition 1 and Lemma 1
# =====================================================================
Om=box(0,0,10,6)
OA=Polygon([(4,1.4),(6.6,2.0),(6.2,4.4),(4.4,3.7)])
F=Om.difference(OA)
s=np.array([1.2,4.8]); t=np.array([9.0,0.8])
cvA,_=convex_vertices(OA); path,L,_=graph(F,np.array(cvA),s,t)
pfull,Lfull,_=graph(F,all_vertices([OA]),s,t)
assert abs(L-Lfull)<1e-9
v=path[1]; rho=0.55
x1=s+0.45*(v-s); x2=np.array([5.0,1.535]) ; x2=np.array(OA.exterior.interpolate(OA.exterior.project(Point(6.0,1.85))).coords[0])
x3=np.array([10.0,3.2])
reg={}
for name,x in [('x1',x1),('x2',x2),('x3',x3),('v',v)]:
    D=Point(x).buffer(rho,256); FD=F.intersection(D)
    reg[name]=dict(point=np.round(x,3).tolist(),convex=bool(abs(FD.convex_hull.area-FD.area)<1e-6))
assert reg['x1']['convex'] and reg['x2']['convex'] and reg['x3']['convex'] and not reg['v']['convex']
OUT['R1a']=dict(path=np.round(path,3).tolist(),length=round(L,4),regular=reg)

fig,axs=plt.subplots(1,3,figsize=(7.0,2.3),constrained_layout=True,gridspec_kw=dict(width_ratios=[1.35,0.8,0.95]))
ax=axs[0]; add(ax,Om,fc='none',ec='k',lw=0.8); add(ax,OA,fc=OBSC,ec='k',lw=0.6)
for name,x in [('x1',x1),('x2',x2),('x3',x3),('v',v)]:
    D=Point(x).buffer(rho,256); add(ax,F.intersection(D),fc='0.82',ec='0.25',lw=0.5,zorder=1)
line(ax,path,'k-',lw=1.5,zorder=3); ax.plot(*s,'ks',ms=3.5,zorder=4); ax.plot(*t,'k^',ms=4,zorder=4)
for name,x,dx,dy,tx in [('x1',x1,-0.05,0.8,'$x_1$'),('x2',x2,0.0,-0.8,'$x_2$'),('x3',x3,-0.75,0.0,'$x_3$'),('v',v,-0.75,-0.1,'$v$')]:
    ax.plot(*x,'ko',ms=2.4,zorder=5); lab(ax,x[0]+dx,x[1]+dy,tx)
lab(ax,s[0]-0.1,s[1]+0.45,'$s$'); lab(ax,t[0]+0.05,t[1]-0.45,'$t$'); lab(ax,5.4,2.9,'$O$'); lab(ax,0.5,0.5,r'$\Omega$')
ax.set_title('(a) regular points $x_1,x_2,x_3$ and a vertex $v$',fontsize=8); frame(ax,Om.bounds,0.15)

# (b) Lemma 1(a): a bend at a reflex vertex can be cut
OL=Polygon([(0,0),(3,0),(3,1),(1,1),(1,3),(0,3)])
r=np.array([1.0,1.0]); u=np.array([2.6,1.9]); w=np.array([1.9,2.6])
assert not OL.buffer(-1e-9).intersects(LineString([u,r,w]))
eps=0.55; d1=(u-r)/np.linalg.norm(u-r); d2=(w-r)/np.linalg.norm(w-r)
tri=Polygon([r,r+eps*d1,r+eps*d2]); assert not tri.intersects(OL.buffer(-1e-9))
ax=axs[1]; add(ax,OL,fc=OBSC,ec='k',lw=0.6); add(ax,tri,fc='0.82',ec='none',zorder=1)
line(ax,[u,r,w],'k-',lw=1.4,zorder=3); line(ax,[r+eps*d1,r+eps*d2],'k--',lw=0.9,zorder=4)
for P,tx,dx,dy in [(u,'$u$',0.2,-0.1),(w,'$w$',-0.1,0.22),(r,'$v$',-0.22,-0.22)]:
    ax.plot(*P,'ko',ms=2.4,zorder=5); lab(ax,P[0]+dx,P[1]+dy,tx)
lab(ax,0.5,1.8,'$O$'); lab(ax,2.1,0.5,r'$\alpha_v=3\pi/2$',fontsize=7)
ax.set_title(r'(b) $\alpha_v\geq\pi$: the bend is cut',fontsize=8); frame(ax,(0,0,3.0,3.0),0.15)

# (c) Lemma 1(b): tangency at a convex vertex
OB=Polygon([(1.0,1.0),(3.0,0.6),(3.4,2.2),(1.8,2.6)])
OC=Polygon([(5.0,0.2),(6.2,0.6),(5.4,1.3)])
OD=Polygon([(5.6,2.9),(6.4,2.7),(6.2,3.3)])
vB=np.array([3.4,2.2]); uq=np.array([5.4,1.3]); qq=np.array([5.6,2.9])
nb=ring_neighbours([OB,OC,OD]); FB=box(0,0,7,3.6).difference(unary_union([OB,OC,OD]))
okk=tangent_ok(vB,uq,nb) and tangent_ok(uq,vB,nb); bad=tangent_ok(vB,qq,nb) and tangent_ok(qq,vB,nb)
assert FB.buffer(1e-7).contains(LineString([vB,uq])) and FB.buffer(1e-7).contains(LineString([vB,qq]))
assert okk and not bad
OUT['R1c']=dict(kept=[vB.tolist(),uq.tolist()],discarded=[vB.tolist(),qq.tolist()])
ax=axs[2]
for O in (OB,OC,OD): add(ax,O,fc=OBSC,ec='k',lw=0.6)
a,b=nb[tuple(np.round(vB,9))]
dd=(uq-vB)/np.linalg.norm(uq-vB); line(ax,[vB-1.6*dd,uq+0.5*dd],':',color='0.35',lw=0.7)
dq=(qq-vB)/np.linalg.norm(qq-vB); line(ax,[vB-1.9*dq,qq+0.6*dq],':',color='0.35',lw=0.7)
line(ax,[vB,uq],'k-',lw=1.3); line(ax,[vB,qq],'k--',lw=1.0)
for P,tx,dx,dy in [(vB,'$v$',0.05,0.28),(a,'$a$',-0.05,-0.27),(b,'$b$',-0.05,0.25),(uq,'$q_1$',-0.32,-0.12),(qq,'$q_2$',-0.1,0.28)]:
    ax.plot(*P,'ko',ms=2.4,zorder=5); lab(ax,P[0]+dx,P[1]+dy,tx)
lab(ax,2.2,1.6,'$O$'); lab(ax,4.55,2.05,'kept',fontsize=7,rotation=-24); lab(ax,4.35,2.75,'removed',fontsize=7,rotation=17)
ax.set_title('(c) tangency at a convex vertex',fontsize=8); frame(ax,(0.8,0.1,6.6,3.4),0.1)
fig.savefig('fig_res_prop1.pdf'); fig.savefig('fig_res_prop1.png',dpi=250); plt.close(fig)

# =====================================================================
# Local pictures: Lemma 2 (A1),(A2) and Lemma 5 / Theorem 2(i)
# =====================================================================
def sector(c,r,a0,a1,n=120):
    th=np.linspace(np.radians(a0),np.radians(a1),n); c=np.asarray(c,float)
    return Polygon([c]+[c+r*np.array([np.cos(x),np.sin(x)]) for x in th])
def ray(ax,c,ang,r,**kw):
    c=np.asarray(c,float); d=np.array([np.cos(np.radians(ang)),np.sin(np.radians(ang))]); line(ax,[c,c+r*d],**kw)
R=1.0; X=np.array([0.0,0.0])
fig,axs=plt.subplots(1,2,figsize=(4.6,2.15),constrained_layout=True)
# (a) A1: x on the boundary of U inside int K
ax=axs[0]
U=sector(X,1.6,-30,60).union(sector(X,1.6,60,200))   # obstacle corner, angle 230 deg
D=Point(X).buffer(R,256); DU=D.difference(U)
assert DU.geom_type=='Polygon'      # D \ U is connected
add(ax,U.intersection(Point(X).buffer(1.45,256)),fc=OBSC,ec='none'); add(ax,DU,fc='0.85',ec='none')
ray(ax,X,-30,1.45,color='k',lw=0.7); ray(ax,X,200,1.45,color='k',lw=0.7)
ax.add_patch(Circle(X,R,fill=False,ec='k',lw=0.6,ls=(0,(3,2)))); ax.plot(*X,'ko',ms=2.6,zorder=5)
lab(ax,0.15,0.18,'$x$'); lab(ax,-0.2,0.75,'$U$'); lab(ax,0.12,-0.62,r'$D\setminus U$',fontsize=7); lab(ax,1.05,-0.95,'$D$',fontsize=7)
ax.set_title(r'(a) (A1): $x\in\partial U\cap\mathrm{int}\,K$',fontsize=8); frame(ax,(-1.45,-1.45,1.45,1.45),0.05)
# (b) A2: x on an edge of K, x in U
ax=axs[1]
Sig=sector(X,R,180,360); UD=sector(X,R,235,300); S1=sector(X,R,180,235); S2=sector(X,R,300,360)
assert abs(Sig.difference(UD).area-(S1.area+S2.area))<1e-3
add(ax,box(-1.45,-1.45,1.45,0),fc='0.97',ec='none'); add(ax,sector(X,1.45,235,300),fc=OBSC,ec='none')
add(ax,S1,fc='0.85',ec='none'); add(ax,S2,fc='0.85',ec='none')
line(ax,[[-1.45,0],[1.45,0]],'k-',lw=0.7); line(ax,[[-R,0],[0,0]],'k-',lw=2.2,solid_capstyle='butt'); line(ax,[[0,0],[R,0]],'k-',lw=2.2,solid_capstyle='butt')
ray(ax,X,235,1.45,color='k',lw=0.7); ray(ax,X,300,1.45,color='k',lw=0.7)
ax.add_patch(Circle(X,R,fill=False,ec='k',lw=0.6,ls=(0,(3,2)))); ax.plot(*X,'ko',ms=2.6,zorder=5)
lab(ax,0,0.2,'$x$'); lab(ax,-0.05,-1.2,'$U$'); lab(ax,-0.68,-0.32,r'$\Sigma_1$',fontsize=7); lab(ax,0.7,-0.3,r'$\Sigma_2$',fontsize=7)
lab(ax,-0.5,0.2,'$[y_1,x]$',fontsize=7); lab(ax,0.55,0.2,'$[x,y_2]$',fontsize=7); lab(ax,1.2,0.55,r'$\partial K$',fontsize=7); lab(ax,1.2,-1.25,r'$K$',fontsize=7)
ax.set_title(r'(b) (A2): $x\in G_Q\cap U$',fontsize=8); frame(ax,(-1.45,-1.45,1.45,0.75),0.05)
fig.savefig('fig_res_genpos.pdf',bbox_inches='tight',pad_inches=0.02); fig.savefig('fig_res_genpos.png',dpi=250,bbox_inches='tight',pad_inches=0.02); plt.close(fig)

fig,axs=plt.subplots(1,3,figsize=(6.4,1.95),constrained_layout=True)
cases=[('(a) edge point, one side kept',180,360,[(180,225,'f'),(225,290,'U'),(290,360,'k')]),
       ('(b) edge point, both sides filled',180,360,[(180,225,'f'),(225,290,'U'),(290,360,'f')]),
       ('(c) hull vertex',200,330,[(200,240,'f'),(240,300,'U'),(300,330,'k')])]
OUT['R5']=[]
for ax,(ttl,k0,k1,parts) in zip(axs,cases):
    Ostar=unary_union([sector(X,R,a,b) for a,b,c in parts if c in 'fU'])
    ang=sum(b-a for a,b,c in parts if c in 'fU'); OUT['R5'].append(dict(case=ttl,angle_of_Ostar_deg=ang,convex_vertex=bool(ang<180)))
    ray(ax,X,k0,1.4,color='k',lw=0.7); ray(ax,X,k1,1.4,color='k',lw=0.7)
    for a,b,c in parts:
        P=sector(X,R,a,b)
        if c=='U': add(ax,P,fc=OBSC,ec='none')
        elif c=='f': add(ax,P,fc='w',ec='none',hatch='/////')
        else: add(ax,P,fc='0.88',ec='none')
    add(ax,Ostar,fc='none',ec='k',lw=1.1)
    ax.add_patch(Circle(X,R,fill=False,ec='k',lw=0.5,ls=(0,(3,2)))); ax.plot(*X,'ko' if ang<180 else 'o',mfc='k' if ang<180 else 'w',mec='k',ms=3,zorder=5)
    lab(ax,0,0.22,'$v$')
    angtxt=r'$<\pi$' if ang<180 else r'$=\pi$'
    lab(ax,0,-1.3,r'angle of $O^*_C$ '+angtxt,fontsize=7)
    ax.set_title(ttl,fontsize=8); frame(ax,(-1.45,-1.45,1.45,0.45),0.05)
fig.savefig('fig_res_reduced_local.pdf',bbox_inches='tight',pad_inches=0.02); fig.savefig('fig_res_reduced_local.png',dpi=250,bbox_inches='tight',pad_inches=0.02); plt.close(fig)

# =====================================================================
# Scene for Lemmas 3-4, Corollary 1, Theorems 1-3
# =====================================================================
from scene import *
VALL=all_vertices(OBS); nbO=ring_neighbours(OBS)
def draw_scene(ax,fill_ids,show_hull=True,shade_kept=True,labels=True):
    for i,x in enumerate(R):
        if i in fill_ids: add(ax,x['poly'],fc='w',ec='none',hatch='/////')
        elif shade_kept and x['ngates']>=2: add(ax,x['poly'],fc='0.9',ec='none')
    for O in OBS: add(ax,O,fc=OBSC,ec='k',lw=0.6)
    if show_hull:
        for K in H: add(ax,K,fc='none',ec='k',lw=0.7,ls=(0,(3,2)))
    add(ax,Om,fc='none',ec='k',lw=0.8)
def gates(ax,ids):
    for i in ids:
        for g in R[i]['gates']:
            c=np.array(g.coords); ax.plot(c[:,0],c[:,1],'k-',lw=2.2,solid_capstyle='butt',zorder=4)
iA=[i for i,x in enumerate(R) if x['ngates']>=2][0]; iN=[i for i,x in enumerate(R) if x['cluster']==0 and x['ngates']==1][0]; iU=[i for i,x in enumerate(R) if x['cluster']==1][0]

# ---------- Figure R3: Lemma 3, Lemma 4, Corollary 1 ----------
QU=R[iU]['poly']; gU=np.array(R[iU]['gates'][0].coords); gU=gU[np.argsort(gU[:,0])]
FU=Om.difference(UU)
# (a) an arbitrary path with an excursion into W_Q through the single gate
sa=np.array([10.6,9.4]); ta=np.array([17.6,9.4]); a1=np.array([13.3,7.5]); b1=np.array([14.6,7.5])
gam=np.array([sa,a1,[13.5,5.6],[14.2,4.4],[14.7,6.0],b1,ta])
assert FU.buffer(1e-7).contains(LineString(gam))
inside=LineString(gam).intersection(QU.buffer(-1e-6)).length>0
gamp=np.array([sa,a1,b1,ta]); assert FU.buffer(1e-7).contains(LineString(gamp))
La=LineString(gam).length; Lb=LineString(gamp).length; assert inside and Lb<La
# (c) Corollary 1: visibility set of p
pc=np.array([10.2,9.8]); VF=visibility_polygon(pc,FU,segments(FU)); VW=VF.intersection(QU)
FUs=Om.difference(UU.union(QU)); VFs=visibility_polygon(pc,FUs,segments(FUs))
assert abs(VFs.area-(VF.area-VW.area))<1e-3*VF.area
OUT['R3']=dict(excursion_len=round(La,3),replaced_len=round(Lb,3),vis_area_F=round(VF.area,3),vis_area_in_W=round(VW.area,3),vis_area_Fprime=round(VFs.area,3))
# (b) shortest path through the two-gate pocket
s0=np.array([1.1,5.2]); t0=np.array([11.3,1.6])
p0,L0,_=graph(F,VALL,s0,t0)
crossA=LineString(p0).intersection(R[iA]['poly'])
ends=[np.array(g.coords) for g in (crossA.geoms if hasattr(crossA,'geoms') else [crossA])]
gA=[LineString(g) for g in R[iA]['gates']]
e0=Point(p0[0]); 
pts_on=[]
for g in ends:
    for P in (g[0],g[-1]):
        pts_on.append([k for k,G in enumerate(gA) if G.distance(Point(P))<1e-6])
OUT['R3']['alley_path']=dict(path=np.round(p0,3).tolist(),length=round(L0,4),excursion_end_gates=pts_on)
fig,axs=plt.subplots(1,3,figsize=(7.0,2.45),constrained_layout=True,gridspec_kw=dict(width_ratios=[1,1.15,1]))
ax=axs[0]; add(ax,QU,fc='w',ec='none',hatch='/////'); add(ax,UU,fc=OBSC,ec='k',lw=0.6)
line(ax,gU,'-',color='0.6',lw=4.0,solid_capstyle='butt',zorder=4)
line(ax,gam,'-',color='0.35',lw=1.0,zorder=5); line(ax,gamp,'k-',lw=1.6,zorder=6)
ax.plot(*sa,'ks',ms=3.5,zorder=7); ax.plot(*ta,'k^',ms=4,zorder=7)
for P,tx,dx,dy in [(a1,r'$\gamma(a_1)$',-1.1,0.4),(b1,r'$\gamma(b_1)$',1.15,0.4)]:
    ax.plot(*P,'ko',ms=2.4,zorder=8); lab(ax,P[0]+dx,P[1]+dy,tx,fontsize=7)
lab(ax,14,3.0,'$U$',color='w'); lab(ax,14,6.6,'$W_Q$',fontsize=7,bbox=dict(fc='w',ec='none',pad=0.5)); lab(ax,13.95,7.95,'$G_Q$',fontsize=7)
lab(ax,sa[0],sa[1]+0.45,'$s$'); lab(ax,ta[0],ta[1]+0.45,'$t$')
ax.set_title('(a) one gate: the excursion is cut',fontsize=8); frame(ax,(10.2,2.2,18.0,10.0),0.1)
ax=axs[1]; draw_scene(ax,[iN]); gates(ax,[iA,iN])
line(ax,p0,'k-',lw=1.5,zorder=6); ax.plot(*s0,'ks',ms=3.5,zorder=7); ax.plot(*t0,'k^',ms=4,zorder=7)
lab(ax,s0[0]-0.1,s0[1]+0.5,'$s$'); lab(ax,t0[0]+0.1,t0[1]+0.5,'$t$'); lab(ax,4.6,3.5,'$Q$',fontsize=7); lab(ax,5.6,6.35,'$g_1$',fontsize=7); lab(ax,7.45,2.75,'$g_2$',fontsize=7)
ax.set_title('(b) two gates: a shortest path crosses',fontsize=8); frame(ax,(0.5,0.9,11.8,7.0),0.1)
ax=axs[2]; add(ax,VF,fc='0.85',ec='none',zorder=0); add(ax,VW,fc='w',ec='none',hatch='/////',zorder=1)
add(ax,UU,fc=OBSC,ec='k',lw=0.6); line(ax,gU,'k-',lw=2.2,solid_capstyle='butt',zorder=4)
ax.plot(*pc,'ko',ms=2.6,zorder=5); lab(ax,pc[0]+0.35,pc[1]-0.3,'$p$')
lab(ax,14,3.0,'$U$',color='w'); lab(ax,11.4,5.0,'$V_F(p)$',fontsize=7)
ax.set_title(r"(c) $V_{F'}(p)=V_F(p)\setminus W_Q$",fontsize=8); frame(ax,(10.2,2.2,18.0,10.0),0.1)
fig.savefig('fig_res_excursion.pdf',bbox_inches='tight',pad_inches=0.02); fig.savefig('fig_res_excursion.png',dpi=250,bbox_inches='tight',pad_inches=0.02); plt.close(fig)

# ---------- Figure R4: Theorems 1, 2 and Corollary 2 ----------
pS,LS,ES=graph(FS,NS,s0,t0,nb=ring_neighbours(OS))
pN,LN,EN=graph(FN,NN,s0,t0)
pC,LC,EC=graph(F,NOBS,s0,t0,nb=nbO)
assert abs(LS-L0)<1e-7 and abs(LC-L0)<1e-7 and LN>L0+1e-3
# graph sizes (node pairs between nodes only, tangency filter)
def gsize(Fx,N,obs):
    nb=ring_neighbours(obs); E=0
    fb=Fx.buffer(1e-7,join_style='mitre')
    for i in range(len(N)):
        for j in range(i+1,len(N)):
            if fb.contains(LineString([N[i],N[j]])) and tangent_ok(N[i],N[j],nb) and tangent_ok(N[j],N[i],nb): E+=1
    return len(N),E
OUT['R4']=dict(s=s0.tolist(),t=t0.tolist(),len_full=round(L0,4),len_convex=round(LC,4),len_reduced=round(LS,4),len_all_hulls=round(LN,4),
    graph_convex=gsize(F,NOBS,OBS),graph_reduced=gsize(FS,NS,OS),pockets=[dict(cluster=x['cluster'],ngates=x['ngates'],area=round(x['poly'].area,3)) for x in R])
fig,axs=plt.subplots(1,3,figsize=(7.0,2.2),constrained_layout=True)
ax=axs[0]; draw_scene(ax,[],shade_kept=False); gates(ax,range(len(R)))
ax.add_collection(LineCollection(np.stack(EC,1)[[i for i in range(len(EC[0])) if True]],colors='0.65',linewidths=0.3,zorder=2))
ax.plot(NOBS[:,0],NOBS[:,1],'ko',ms=2,zorder=5); line(ax,pC,'k-',lw=1.5,zorder=6)
ax.set_title(r'(a) $F$, $N(\mathcal{O})$, length %.3f'%LC,fontsize=8)
ax=axs[1]
for O in OS: add(ax,O,fc=OBSC,ec='k',lw=0.6)
add(ax,Om,fc='none',ec='k',lw=0.8); add(ax,R[iA]['poly'],fc='0.9',ec='none',zorder=0)
ax.add_collection(LineCollection(np.stack(ES,1),colors='0.65',linewidths=0.3,zorder=2))
ax.plot(NS[:,0],NS[:,1],'ko',ms=2,zorder=5); line(ax,pS,'k-',lw=1.5,zorder=6)
ax.set_title(r'(b) $F^*$, $N^*$, length %.3f'%LS,fontsize=8)
ax=axs[2]
for O in ON: add(ax,O,fc=OBSC,ec='k',lw=0.6)
add(ax,Om,fc='none',ec='k',lw=0.8)
line(ax,pS,':',color='0.3',lw=1.0,zorder=5); line(ax,pN,'k-',lw=1.5,zorder=6)
ax.set_title(r'(c) all pockets filled, length %.3f'%LN,fontsize=8)
for ax in axs:
    ax.plot(*s0,'ks',ms=3.5,zorder=7); ax.plot(*t0,'k^',ms=4,zorder=7); lab(ax,s0[0],s0[1]+0.6,'$s$'); lab(ax,t0[0],t0[1]+0.6,'$t$')
    frame(ax,(0.5,0.9,17.0,9.0),0.1)
fig.savefig('fig_res_reduction.pdf',bbox_inches='tight',pad_inches=0.02); fig.savefig('fig_res_reduction.png',dpi=250,bbox_inches='tight',pad_inches=0.02); plt.close(fig)

# ---------- Figure R6: Theorem 3, query from a filled pocket ----------
sq=np.array([14.0,4.4]); tq=np.array([1.1,5.2])
pT,LT,_=graph(F,VALL,sq,tq)                      # ground truth in F
Fopen=FS.union(QU)                                # F*_S: reopen the pocket of s
Oq=[O.difference(QU) if O.intersects(QU) else O for O in OS]
NQall=np.array(sum([convex_vertices(O)[0] for O in Oq],[]))
NQ=np.array([v for v in NQall if QU.distance(Point(v))<1e-7])
Nst=NS[[i for i in range(len(NS)) if True]]
# E*: tangency-filtered edges among N*; E_Q: edges from N_Q, no filter
fbS=FS.buffer(1e-7,join_style='mitre'); fbO=Fopen.buffer(1e-7,join_style='mitre'); nbS=ring_neighbours(OS)
Estar=[(a,b) for i,a in enumerate(NS) for b in NS[i+1:] if fbS.contains(LineString([a,b])) and tangent_ok(a,b,nbS) and tangent_ok(b,a,nbS)]
NSQ=np.vstack([NS,NQ]); EQ=[]
for a in NQ:
    for b in NSQ:
        if not np.allclose(a,b) and fbO.contains(LineString([a,b])): EQ.append((a,b))
nodes=np.vstack([NSQ,sq,tq]); idx={tuple(np.round(p,9)):k for k,p in enumerate(nodes)}
E=[(idx[tuple(np.round(a,9))],idx[tuple(np.round(b,9))]) for a,b in Estar+EQ]
for k,p in enumerate(nodes[:-2]):
    for q,kk in ((sq,len(nodes)-2),(tq,len(nodes)-1)):
        if fbO.contains(LineString([p,q])): E.append((k,kk))
if fbO.contains(LineString([sq,tq])): E.append((len(nodes)-2,len(nodes)-1))
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
I=np.array([e[0] for e in E]); J=np.array([e[1] for e in E]); w=np.linalg.norm(nodes[I]-nodes[J],axis=1); n=len(nodes)
M=coo_matrix((np.r_[w,w],(np.r_[I,J],np.r_[J,I])),shape=(n,n)).tocsr(); d,pr=dijkstra(M,directed=False,indices=n-2,return_predecessors=True)
seq=[n-1]
while seq[-1]!=n-2: seq.append(pr[seq[-1]])
pQ=nodes[seq[::-1]]; LQ=float(d[n-1])
assert abs(LQ-LT)<1e-7
inNS=[bool(np.min(np.linalg.norm(NS-v,axis=1))<1e-7) for v in NQ]
OUT['R6']=dict(s=sq.tolist(),t=tq.tolist(),len_truth=round(LT,4),len_algorithm=round(LQ,4),N_Q=np.round(NQ,3).tolist(),N_Q_in_Nstar=inNS,n_EQ=len(EQ),n_Estar=len(Estar))
fig,ax=plt.subplots(figsize=(4.4,2.6),constrained_layout=True)
for O in Oq: add(ax,O,fc=OBSC,ec='k',lw=0.6)
add(ax,Om,fc='none',ec='k',lw=0.8); add(ax,R[iA]['poly'],fc='0.9',ec='none',zorder=0)
ax.add_collection(LineCollection([[a,b] for a,b in Estar],colors='0.7',linewidths=0.3,zorder=2))
ax.add_collection(LineCollection([[a,b] for a,b in EQ],colors='0.25',linewidths=0.45,linestyles=(0,(2,1.5)),zorder=3))
ax.plot(NS[:,0],NS[:,1],'ko',ms=2,zorder=5)
for v,f in zip(NQ,inNS): ax.plot(*v,'o',mfc='k' if f else 'w',mec='k',ms=3.4,mew=0.7,zorder=6)
line(ax,pQ,'k-',lw=1.5,zorder=7); ax.plot(*sq,'ks',ms=3.5,zorder=8); ax.plot(*tq,'k^',ms=4,zorder=8)
lab(ax,sq[0]+0.4,sq[1],'$s$'); lab(ax,tq[0],tq[1]+0.6,'$t$'); lab(ax,14,6.0,'$Q$',fontsize=8)
frame(ax,(0.5,0.9,17.0,9.0),0.1)
fig.savefig('fig_res_pocketquery.pdf',bbox_inches='tight',pad_inches=0.02); fig.savefig('fig_res_pocketquery.png',dpi=250,bbox_inches='tight',pad_inches=0.02); plt.close(fig)

json.dump(OUT,open('results_figs.json','w'),indent=1,default=float)
print(json.dumps(OUT,default=float))
