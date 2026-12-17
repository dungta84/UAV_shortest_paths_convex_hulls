# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import numpy as np, matplotlib, json
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from shapely.geometry import Polygon, Point, box, LineString
from shapely.ops import unary_union
from geo import *
plt.rcParams.update({'mathtext.fontset':'cm','font.family':'serif','font.size':8,'axes.linewidth':0.6,'pdf.fonttype':42,'hatch.linewidth':0.5})
OUT={}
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
OBSC='0.55'
# ================= Figure: setting =================
Om=box(0,0,14,9)
O1=Polygon([(2,1),(6,1),(6,2.2),(3.2,2.2),(3.2,6),(2,6)])
O2=Polygon([(8,4.2),(12,4.2),(12,8),(8,8)],[[(9,5.2),(11,5.2),(11,7),(9,7)]])
O3=Polygon([(7,0.8),(10.5,1.2),(8.4,3.2)])
OBS=[O1,O2,O3]; F=Om.difference(unary_union(OBS)); Fmain=max(polys(F),key=lambda g:g.area)
p=(4.6,3.6); V=visibility_polygon(p,Fmain,segments(Fmain))
s=np.array([1.0,0.6]); t=np.array([13.2,6.0])
cv=[];rf=[]
for O in OBS:
    a,b=convex_vertices(O); cv+=a; rf+=b
cv=np.array(cv); rf=np.array(rf)
path,L,(EA,EB)=shortest(Fmain,cv,s,t)
OUT['setting']=dict(n_convex=len(cv),n_nonconvex=len(rf),path_len=round(float(L),3),path=np.round(path,3).tolist(),vis_area=round(V.area,3),F_components=len(polys(F)))
fig,axs=plt.subplots(1,3,figsize=(7.0,2.35),constrained_layout=True,gridspec_kw=dict(width_ratios=[1,1,0.62]))
ax=axs[0]; add(ax,Om,fc='none',ec='k',lw=0.8)
for O in OBS: add(ax,O,fc=OBSC,ec='k',lw=0.6)
add(ax,V,fc='0.85',ec='0.3',lw=0.5,zorder=0)
ax.plot(*p,'ko',ms=3); lab(ax,p[0]+0.45,p[1]+0.35,'$p$')
lab(ax,4.3,4.9,'$V_F(p)$'); lab(ax,2.6,3.9,'$O_1$'); lab(ax,8.5,1.75,'$O_3$'); lab(ax,10,7.6,'$O_2$',color='w'); lab(ax,10,6.1,'hole',fontsize=7)
lab(ax,13.3,8.5,r'$\Omega$'); ax.set_title('(a) free space and visibility set',fontsize=8); frame(ax,Om.bounds)
ax=axs[1]; add(ax,Om,fc='none',ec='k',lw=0.8)
for O in OBS: add(ax,O,fc=OBSC,ec='k',lw=0.6)
ax.add_collection(matplotlib.collections.LineCollection(np.stack([EA,EB],1),colors='0.6',linewidths=0.3))
ax.plot(cv[:,0],cv[:,1],'ko',ms=2.6,zorder=4); ax.plot(rf[:,0],rf[:,1],'o',mfc='w',mec='k',ms=2.6,mew=0.6,zorder=4)
ax.plot(path[:,0],path[:,1],'k-',lw=1.6,zorder=5); ax.plot(*s,'ks',ms=3.5,zorder=6); ax.plot(*t,'k^',ms=4,zorder=6)
lab(ax,s[0]+0.1,s[1]+0.55,'$s$'); lab(ax,t[0],t[1]-0.55,'$t$')
ax.set_title('(b) convex vertices, graph, shortest path',fontsize=8); frame(ax,Om.bounds)
ax=axs[2]
P1=box(0,3.2,2.2,5.4); P2=box(2.2,5.4,4.4,7.6); add(ax,unary_union([P1,P2]),fc=OBSC,ec='k',lw=0.6)
ax.plot(2.2,5.4,'o',mfc='w',mec='k',ms=4); lab(ax,2.2,8.3,'pinch point\n(excluded)',fontsize=7)
ring=Polygon([(0.2,0.2),(4.2,0.2),(4.2,2.6),(0.2,2.6)],[[(1.2,0.9),(2.2,0.2),(3.2,0.9),(2.2,1.9)]])
add(ax,ring,fc=OBSC,ec='k',lw=0.6); ax.plot(2.2,0.2,'o',mfc='w',mec='k',ms=4)
ax.set_title('(c) not obstacles',fontsize=8); frame(ax,(0,0,4.4,8.9))
fig.savefig('fig_def_setting.pdf'); fig.savefig('fig_def_setting.png',dpi=250); plt.close(fig)
# ================= Figure: hull-separated partition =================
A1=unary_union([box(0,0,4,0.8),box(0,0,0.8,4)])
A2=box(3,1.5,6,2.3); A3=box(3.5,2.8,4.3,3.4); A4=box(7.4,0,8.4,1.0)
OBSB=[A1,A2,A3,A4]; cl,H,hist=clusters(OBSB)
pair=[(i+1,j+1) for i in range(4) for j in range(i+1,4) if OBSB[i].convex_hull.intersects(OBSB[j].convex_hull)]
OUT['cluster']=dict(pairwise_hull_intersections=pair,clusters=[[i+1 for i in c] for c in cl],merges=[([i+1 for i in a],[j+1 for j in b]) for a,b in hist],
    A3_meets_K12=bool(A3.intersects(unary_union([A1,A2]).convex_hull)))
fig,axs=plt.subplots(1,3,figsize=(7.0,2.0),constrained_layout=True)
names=['$O_1$','$O_2$','$O_3$','$O_4$']; cen=[(0.4,3.3),(5.2,1.9),(3.9,3.1),(7.9,0.5)]
for k,ax in enumerate(axs):
    for i,O in enumerate(OBSB):
        add(ax,O,fc=OBSC,ec='k',lw=0.6); lab(ax,*cen[i],names[i],fontsize=7)
    if k==0: hulls=[O.convex_hull for O in OBSB]; ttl='(a) hulls of single obstacles'
    elif k==1: hulls=[unary_union([A1,A2]).convex_hull,A3.convex_hull,A4]; ttl='(b) after merging $O_1,O_2$'
    else: hulls=H; ttl=r'(c) clusters of $\mathcal{P}^*$'
    for h in hulls: add(ax,h,fc='none',ec='k',lw=0.8,ls=(0,(3,2)))
    ax.set_title(ttl,fontsize=8); frame(ax,(0,0,8.4,4.3),0.25)
fig.savefig('fig_def_cluster.pdf'); fig.savefig('fig_def_cluster.png',dpi=250); plt.close(fig)
# ================= Figure: gates sharing a hull vertex =================
Agate=Polygon([(0,0),(3.6,0),(3.6,0.8),(0.8,0.8),(0.8,2.5),(0,2.5)])
Bgate=Polygon([(8,0),(4.4,0),(4.4,0.8),(7.2,0.8),(7.2,2.5),(8,2.5)])
Cgate=Polygon([(3.0,1.0),(5.0,1.0),(5.0,1.3),(4.15,1.3),(4.15,5.4),(4,6),(3.85,5.4),(3.85,1.3),(3.0,1.3)])
OBSG=[Agate,Bgate,Cgate]; cl,H,_=clusters(OBSG); R=pockets(OBSG,cl,H)
OUT['gates']=dict(clusters=[[i+1 for i in c] for c in cl],hull=np.round(np.array(H[0].exterior.coords),3).tolist(),
    pockets=[dict(area=round(x['poly'].area,3),ngates=x['ngates'],gates=[np.round(np.array(g.coords),3).tolist() for g in x['gates']]) for x in R])
fig,ax=plt.subplots(figsize=(3.3,2.6),constrained_layout=True)
for x in R: add(ax,x['poly'],fc='0.88',ec='none')
for O in OBSG: add(ax,O,fc=OBSC,ec='k',lw=0.6)
add(ax,H[0],fc='none',ec='k',lw=0.8,ls=(0,(3,2)))
for x in R:
    for k,g in enumerate(x['gates']):
        c=np.array(g.coords); ax.plot(c[:,0],c[:,1],'k-',lw=2.2,solid_capstyle='butt')
ax.plot(4,6,'o',mfc='w',mec='k',ms=4,zorder=5); lab(ax,4.0,6.45,'$v$')
lab(ax,1.6,4.6,'$g_1$'); lab(ax,6.4,4.6,'$g_2$'); lab(ax,4.0,-0.35,'$g_3$'); lab(ax,2.2,2.4,'$Q$')
lab(ax,0.35,1.6,'$O_1$',fontsize=7); lab(ax,7.62,1.6,'$O_2$',fontsize=7); lab(ax,4.6,3.6,'$O_3$',fontsize=7)
frame(ax,(0,0,8,6.2),0.45); fig.savefig('fig_def_gates.pdf'); fig.savefig('fig_def_gates.png',dpi=250); plt.close(fig)
# ================= Figure: reduced obstacles =================
L1=Polygon([(0,0),(4,0),(4,1),(1,1),(1,4),(0,4)])
L2=Polygon([(2.2,2.2),(6,2.2),(6,2.6),(5,2.6),(5,3.4),(6,3.4),(6,3.8),(2.2,3.8)])
OBSR=[L1,L2]; cl,H,_=clusters(OBSR); R=pockets(OBSR,cl,H)
filled=[x['poly'] for x in R if x['ngates']<=1]; kept=[x['poly'] for x in R if x['ngates']>=2]
Ostar=H[0].difference(unary_union(kept)) if kept else H[0]
NO=[];
for O in OBSR: NO+=convex_vertices(O)[0]
NS=convex_vertices(Ostar)[0]
NO=np.array(NO); NS=np.array(NS)
removed=[tuple(v) for v in NO if np.min(np.linalg.norm(NS-v,axis=1))>1e-6]
OUT['reduced']=dict(pockets=[dict(area=round(x['poly'].area,3),ngates=x['ngates'],gates=[np.round(np.array(g.coords),3).tolist() for g in x['gates']]) for x in R],
    n_NO=len(NO),n_Nstar=len(NS),removed=removed,hull=np.round(np.array(H[0].exterior.coords),3).tolist(),Nstar=np.round(NS,3).tolist())
fig,axs=plt.subplots(1,2,figsize=(6.0,2.3),constrained_layout=True)
ax=axs[0]
for x in R:
    if x['ngates']>=2: add(ax,x['poly'],fc='0.88',ec='none')
    else: add(ax,x['poly'],fc='w',ec='none',hatch='/////')
for O in OBSR: add(ax,O,fc=OBSC,ec='k',lw=0.6)
add(ax,H[0],fc='none',ec='k',lw=0.8,ls=(0,(3,2)))
for x in R:
    for g in x['gates']:
        c=np.array(g.coords); ax.plot(c[:,0],c[:,1],'k-',lw=2.2,solid_capstyle='butt')
ax.plot(NO[:,0],NO[:,1],'ko',ms=2.6,zorder=5)
lab(ax,0.45,2.5,'$O_1$',fontsize=7); lab(ax,3.6,3.0,'$O_2$',fontsize=7); lab(ax,1.6,1.6,'$Q_1$'); lab(ax,5.5,3.0,'$Q_2$',fontsize=7)
ax.set_title(r'(a) obstacles, $K_C$, pockets, $N(\mathcal{O})$',fontsize=8); frame(ax,(0,0,6,4),0.3)
ax=axs[1]; add(ax,Ostar,fc=OBSC,ec='k',lw=0.6)
ax.plot(NS[:,0],NS[:,1],'ko',ms=2.6,zorder=5)
for v in removed: ax.plot(*v,'x',color='k',ms=5,mew=0.8,zorder=5)
lab(ax,3.0,1.3,'$Q_1$ (kept)',fontsize=7); lab(ax,3.0,0.45,'$O^*_C$',color='w',fontsize=7)
ax.set_title(r'(b) reduced obstacle $O^*_C$ and $N^*$',fontsize=8); frame(ax,(0,0,6,4),0.3)
fig.savefig('fig_def_reduced.pdf'); fig.savefig('fig_def_reduced.png',dpi=250); plt.close(fig)
json.dump(OUT,open('defs.json','w'),indent=1,default=float); print(json.dumps(OUT,default=float)[:3000])
