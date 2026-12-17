# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
import numpy as np, pickle, cv2, matplotlib, shapely
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch, Patch
from matplotlib.path import Path
from matplotlib.lines import Line2D
from shapely.geometry import Point
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
plt.rcParams.update({'font.family':'serif','font.size':8,'axes.linewidth':0.6,'pdf.fonttype':42,'hatch.linewidth':0.5})
MPP=50/67.0
import os, sys, json
import pathlib
from shapely.geometry import Polygon
ROOT=pathlib.Path(__file__).resolve().parents[1]
# Figures show the digitised building outlines only; no satellite image is used.
CG=len(sys.argv)>1 and sys.argv[1]=='cg'   # 'cg': labels and file name of the computational-geometry version
d=pickle.load(open(ROOT/'results'/'case_r3.pkl','rb')); D=d['D']
POLYS={b['id']:Polygon(b['exterior'],b['interiors']) for b in json.load(open(ROOT/'data'/'building_outlines_govap.json'))['buildings']}
X0,X1,Y0,Y1=260,1020,5,812
def bg(ax,fade=0.6,x0=X0,x1=X1,y0=Y0,y1=Y1):
    for P in POLYS.values():
        ax.add_patch(matplotlib.patches.Polygon(np.asarray(P.exterior.coords),closed=True,fc='none',ec='0.55',lw=0.35,zorder=1))
    ax.set_xlim(x0,x1); ax.set_ylim(y1,y0); ax.set_xticks([]); ax.set_yticks([])
def add(ax,g,**kw):
    for p in ([g] if g.geom_type=='Polygon' else list(g.geoms)):
        if p.geom_type!='Polygon': continue
        v=[];c=[]
        for ring in [p.exterior,*p.interiors]:
            a=np.asarray(ring.coords); v+=list(a); c+=[Path.MOVETO]+[Path.LINETO]*(len(a)-2)+[Path.CLOSEPOLY]
        ax.add_patch(PathPatch(Path(v,c),**kw))
def scalebar(ax,x,y,m=50):
    L=m/MPP; ax.plot([x,x+L],[y,y],'k-',lw=1.6,solid_capstyle='butt',zorder=9)
    ax.text(x+L/2,y-4,f'{m} m',ha='center',va='bottom',fontsize=7,zorder=9,bbox=dict(fc='w',ec='none',pad=0.8,alpha=0.85))
# ---------- Fig: construction ----------
fig,ax=plt.subplots(figsize=(5.2,5.5),constrained_layout=True); bg(ax)
for P in POLYS.values(): ax.add_patch(matplotlib.patches.Polygon(np.asarray(P.exterior.coords),closed=True,fc='0.35',ec='none',alpha=0.8,zorder=2))
for o in D['OBS']: add(ax,o,fc='none',ec='k',lw=0.5,zorder=3)
for K in D['H']: add(ax,K,fc='none',ec='k',lw=0.8,ls=(0,(4,2)),zorder=4)
for x in D['REG']:
    if x['nedges']==1: add(ax,x['poly'],fc='w',ec='none',hatch='/////',alpha=0.9,zorder=3)
    elif x['nedges']>=2: add(ax,x['poly'],fc='0.85',ec='none',alpha=0.9,zorder=3)
    else: add(ax,x['poly'],fc='0.15',ec='none',alpha=0.9,zorder=3)
    for gt in x['gates']:
        c=np.asarray(gt.coords); ax.plot(c[:,0],c[:,1],color='k',lw=2.0,solid_capstyle='butt',zorder=5)
scalebar(ax,X1-110,Y1-20)
ax.legend(handles=[Patch(fc='0.35',alpha=0.8,label='building outline $S_i$'),Line2D([],[],color='k',lw=0.5,label='obstacle $S_i\\oplus Q_r$ (merged)'),
    Line2D([],[],color='k',lw=0.8,ls=(0,(4,2)),label='cluster hull $K_C$'),Line2D([],[],color='k',lw=2,label='gate'),
    Patch(fc='w',ec='k',hatch='/////',lw=0.4,label='one-gate pocket (filled)'),Patch(fc='0.85',ec='k',lw=0.4,label='pocket with $\\geq 2$ gates (kept)'),
    Patch(fc='0.15',label='pocket with no gate')],loc='lower left',fontsize=6,framealpha=0.92)
OUTD=ROOT/'figures'/'out'; OUTD.mkdir(exist_ok=True)
fig.savefig(OUTD/'fig_construction.pdf'); fig.savefig(OUTD/'fig_construction.png',dpi=300); plt.close(fig)
# ---------- Fig: graphs and path ----------
i=162; s,t=d['S'][i],d['T'][i]
def path(G,free):
    fb=free.buffer(0.02,join_style='mitre'); shapely.prepare(fb)
    P=G['P']; n=len(P); allp=np.vstack([P,s,t]); qi=np.repeat([n,n+1],n); ni=np.tile(np.arange(n),2)
    v=shapely.contains(fb,shapely.linestrings(np.stack([allp[qi],allp[ni]],1))); qi,ni=qi[v],ni[v]
    e=np.unique(np.sort(np.stack([np.r_[G['I'],qi],np.r_[G['J'],ni]],1),axis=1),axis=0); w=np.linalg.norm(allp[e[:,0]]-allp[e[:,1]],axis=1)
    M=coo_matrix((np.r_[w,w],(np.r_[e[:,0],e[:,1]],np.r_[e[:,1],e[:,0]])),shape=(n+2,n+2)).tocsr()
    dist,pred=dijkstra(M,directed=False,indices=n,return_predecessors=True); seq=[n+1]
    while seq[-1]!=n: seq.append(pred[seq[-1]])
    return allp[seq[::-1]],dist[n+1]*MPP
fig,axs=plt.subplots(1,2,figsize=(6.9,3.9),constrained_layout=True)
for ax,name,free,title in ((axs[0],'convex',d['F'],'(a) Tangent graph' if CG else '(a) Convex-vertex visibility graph'),(axs[1],'hull',d['Fs'],'(b) Hull-reduced graph' if CG else '(b) Hull-reduced visibility graph')):
    bg(ax,fade=0.75)
    obst=d['D']['OMEGA'].difference(free) if name=='hull' else None
    if name=='hull': add(ax,obst,fc='0.55',ec='k',lw=0.4,alpha=0.7,zorder=2)
    else:
        for o in D['OBS']: add(ax,o,fc='0.55',ec='k',lw=0.4,alpha=0.7,zorder=2)
    G=d['G'][name]; P=G['P']
    segs=np.stack([P[G['I']],P[G['J']]],1)
    ax.add_collection(matplotlib.collections.LineCollection(segs,colors='0.25',linewidths=0.25,zorder=3))
    ax.plot(P[:,0],P[:,1],'o',ms=1.3,color='k',zorder=4)
    pth,Lp=path(G,free); ax.plot(pth[:,0],pth[:,1],'k-',lw=1.8,zorder=6); ax.plot(*s,'ko',ms=4,zorder=7); ax.plot(*t,'k*',ms=8,mfc='w',mew=0.9,zorder=7)
    ax.set_title(f'{title}\n{len(P)} nodes, {len(G["I"])} edges, path {Lp:.1f} m',fontsize=8)
    scalebar(ax,X1-110,Y1-20)
GN='fig_graphs_cg' if CG else 'fig_graphs'
fig.savefig(OUTD/f'{GN}.pdf',bbox_inches='tight'); fig.savefig(OUTD/f'{GN}.png',dpi=300,bbox_inches='tight'); plt.close(fig)
print('ok')
