# Author: Tran Anh Dung (Trần Anh Dũng)
#   Institute of Mathematical and Computational Sciences (IMACS), Ho Chi Minh City University of Technology,
#   and Industrial University of Ho Chi Minh City, Vietnam
#   tadung.sdh231@hcmut.edu.vn, trananhdung@iuh.edu.vn
# Copyright (c) 2026 Tran Anh Dung. Released under the MIT License (see LICENSE).
"""Supplementary video: shortest UAV path in an urban scene by the convex-hull reduction of the visibility graph.
Usage: python3 render.py preview   (writes key frames)  |  python3 render.py video"""
import sys, os, pickle, subprocess, heapq, numpy as np, shapely, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch
from matplotlib.path import Path
from matplotlib.collections import LineCollection
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'src'))
from visgraph import build, query, MPP
from shapely.geometry import Point, LineString
from shapely.ops import unary_union
P=pickle.load(open('prep.pkl','rb')); D=P['D']; F=P['F']; Fs=P['Fs']; Fn=P['Fn']; OST=P['OSTAR']
S_,T_=P['cand']; A=553; s=S_[A]; t=T_[A]
OBS=D['OBS']; REG=D['REG']; H=D['H']; OM=D['OMEGA']
gF=build(F,'convex',True); gS=build(Fs,'convex',True); gN=build(Fn,'convex',True)
LS,pS,_=query(gS,s[None],t[None]); LF,pF,_=query(gF,s[None],t[None]); LN,pN,_=query(gN,s[None],t[None])
LS,LF,LN=float(LS[0]),float(LF[0]),float(LN[0]); pS,pF,pN=pS[0],pF[0],pN[0]
assert abs(LS-LF)<1e-6 and LN>LS+1
NV=sum(len(p.exterior.coords)-1+sum(len(r.coords)-1 for r in p.interiors) for p in OBS)
NF=len(gF['P']); NS=len(gS['P']); EF=len(gF['I']); ES=len(gS['I'])
cnt=[sum(1 for r in REG if (r['ngates']==k if k<2 else r['ngates']>=2)) for k in (0,1,2)]
# ---- Dijkstra on the reduced graph with s,t, recording the settling order
Pn=gS['P']; n=len(Pn); allp=np.vstack([Pn,s,t]); fb=gS['fb']
E=[(i,j) for i,j in zip(gS['I'],gS['J'])]
for q,k in ((s,n),(t,n+1)):
    v=shapely.contains(fb,shapely.linestrings(np.stack([np.repeat(q[None],n,0),Pn],1)))
    E+=[(k,i) for i in np.where(v)[0]]
adj=[[] for _ in range(n+2)]
for i,j in E:
    w=np.linalg.norm(allp[i]-allp[j]); adj[i].append((j,w)); adj[j].append((i,w))
dist=np.full(n+2,np.inf); pred=-np.ones(n+2,int); dist[n]=0; h=[(0.0,n)]; order=[]; done=np.zeros(n+2,bool)
while h:
    d,u=heapq.heappop(h)
    if done[u]: continue
    done[u]=True; order.append(u)
    if u==n+1: break
    for v,w in adj[u]:
        if d+w<dist[v]: dist[v]=d+w; pred[v]=u; heapq.heappush(h,(d+w,v))
assert abs(dist[n+1]*MPP-LS)<1e-6
seq=[n+1]
while seq[-1]!=n: seq.append(pred[seq[-1]])
pathD=allp[seq[::-1]]
STATS=dict(m=len(OBS),nv=NV,k=len(D['cl']),pockets=cnt,NF=NF,EF=EF,NS=NS,ES=ES,LS=LS,LF=LF,LN=LN,settled=len(order),Esq=len(E))
# ---------------------------------------------------------------- drawing
W,Hh=1280,720; FPS=30
C=dict(obs='#5f6368',edge='#202124',fill='#e8a65d',kept='#8fbcdb',gate='#000000',hull='#3c4043',
       graph='#b0b4b9',set='#1f5f8b',front='#7fb0d4',path='#c0392b',bg='#ffffff',txt='#202124')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':15,'mathtext.fontset':'dejavusans'})
def patches(geoms):
    v=[];c=[]
    for g in geoms:
        for p in ([g] if g.geom_type=='Polygon' else list(g.geoms)):
            if p.geom_type!='Polygon': continue
            for ring in [p.exterior,*p.interiors]:
                a=np.asarray(ring.coords); v+=list(a); c+=[Path.MOVETO]+[Path.LINETO]*(len(a)-2)+[Path.CLOSEPOLY]
    return Path(v,c)
def newfig():
    fig=plt.figure(figsize=(W/100,Hh/100),dpi=100,facecolor=C['bg'])
    ax=fig.add_axes([0.012,0.02,0.565,0.96]); ax.set_aspect('equal'); ax.axis('off')
    x0,y0,x1,y1=OM.bounds; pad=14
    ax.set_xlim(x0-pad,x1+pad); ax.set_ylim(y1+pad,y0-pad)        # image coordinates: y downward
    tx=fig.add_axes([0.6,0.02,0.39,0.96]); tx.axis('off'); tx.set_xlim(0,1); tx.set_ylim(0,1)
    return fig,ax,tx
def scalebar(ax):
    x0,y0,x1,y1=OM.bounds; L=100/MPP; xa=x0+20; ya=y1-18
    ax.plot([xa,xa+L],[ya,ya],'-',color=C['txt'],lw=3,solid_capstyle='butt'); ax.text(xa+L/2,ya-10,'100 m',ha='center',va='bottom',fontsize=12,color=C['txt'])
def frame_border(ax):
    ax.add_patch(PathPatch(patches([OM]),fc='none',ec='#9aa0a6',lw=1.0))
def panel(tx,step,title,lines,stepn=None):
    tx.cla(); tx.axis('off'); tx.set_xlim(0,1); tx.set_ylim(0,1)
    if step: tx.text(0.0,0.95,step,fontsize=14,color='#5f6368',va='top')
    tx.text(0.0,0.89,title,fontsize=22,fontweight='bold',color=C['txt'],va='top',wrap=True)
    y=0.76
    for ln in lines:
        if ln=='': y-=0.035; continue
        tx.text(0.0,y,ln,fontsize=15.5,color=C['txt'],va='top'); y-=0.062
def legend(tx,items,y0=0.20):
    for k,(kind,col,lab) in enumerate(items):
        y=y0-k*0.055
        if kind=='patch': tx.add_patch(plt.Rectangle((0.0,y-0.018),0.05,0.032,fc=col,ec='none'))
        elif kind=='line': tx.plot([0,0.05],[y-0.002,y-0.002],'-',color=col,lw=3)
        elif kind=='dash': tx.plot([0,0.05],[y-0.002,y-0.002],'--',color=col,lw=1.5)
        elif kind=='dot': tx.plot([0.025],[y-0.002],'o',color=col,ms=6)
        tx.text(0.075,y,lab,fontsize=13.5,va='center',color=C['txt'])
def endpoints(ax,alpha=1):
    ax.plot(*s,'s',color=C['txt'],ms=9,alpha=alpha,zorder=20); ax.plot(*t,'^',color=C['txt'],ms=11,alpha=alpha,zorder=20)
    ax.text(s[0]+14,s[1]-12,'s',fontsize=17,fontweight='bold',alpha=alpha,zorder=20); ax.text(t[0]+4,t[1]-30,'t',fontsize=17,fontweight='bold',alpha=alpha,zorder=20)
def grab(fig):
    fig.canvas.draw(); return np.asarray(fig.canvas.buffer_rgba())[:,:,:3].copy()
class Enc:
    def __init__(self,name,fade_in=0,fade_out=0,dur=None):
        self.name=name; self.tmp=name.replace('.mp4','.part.mp4')
        vf=['format=yuv420p']
        if fade_in: vf.append('fade=t=in:st=0:d=%g'%fade_in)
        if fade_out: vf.append('fade=t=out:st=%g:d=%g'%(dur-fade_out,fade_out))
        self.p=subprocess.Popen(['ffmpeg','-y','-loglevel','error','-f','rawvideo','-pix_fmt','rgb24','-s','%dx%d'%(W,Hh),'-r',str(FPS),'-i','-',
            '-vf',','.join(vf),'-c:v','libx264','-crf','18','-preset','veryfast','-pix_fmt','yuv420p','-r',str(FPS),self.tmp],stdin=subprocess.PIPE)
    def put(self,img): self.p.stdin.write(img.tobytes())
    def close(self):
        self.p.stdin.close(); assert self.p.wait()==0; os.replace(self.tmp,self.name)
def still(name,img,dur,fi=0.5,fo=0.5):
    e=Enc(name,fi,fo,dur)
    for _ in range(int(round(dur*FPS))): e.put(img)
    e.close()
def ease(x): x=np.clip(x,0,1); return x*x*(3-2*x)
# ------------------------------------------------------------- base layers
def base(ax,obs_alpha=1.0,hulls=0.0,pockets=None,ostar=False):
    frame_border(ax); scalebar(ax)
    if pockets is not None:
        filled=[r['poly'] for r in REG if r['nedges']<=1]; kept=[r['poly'] for r in REG if r['nedges']>=2]
        a=pockets
        if kept: ax.add_patch(PathPatch(patches(kept),fc=C['kept'],ec='none',alpha=a))
        if filled: ax.add_patch(PathPatch(patches(filled),fc=C['fill'],ec='none',alpha=a))
    if ostar:
        ax.add_patch(PathPatch(patches(OST),fc='#9aa0a6',ec=C['edge'],lw=0.6))
        kept=[r['poly'] for r in REG if r['nedges']>=2]
        ax.add_patch(PathPatch(patches(kept),fc=C['kept'],ec='none',alpha=0.55))
    ax.add_patch(PathPatch(patches(OBS),fc=C['obs'],ec=C['edge'],lw=0.6,alpha=obs_alpha))
    if hulls>0:
        ax.add_patch(PathPatch(patches(H),fc='none',ec=C['hull'],lw=1.1,ls=(0,(4,2.5)),alpha=hulls))
def gates(ax,alpha=1):
    segs=[np.asarray(g.coords) for r in REG for g in r['gates']]
    ax.add_collection(LineCollection(segs,colors=C['gate'],linewidths=2.6,alpha=alpha,zorder=6))
# ---------------------------------------------------------------- scenes
def sc_title():
    fig=plt.figure(figsize=(W/100,Hh/100),dpi=100,facecolor=C['bg'])
    fig.text(0.5,0.62,'Shortest path planning for UAVs in urban environments',ha='center',fontsize=26,fontweight='bold',color=C['txt'])
    fig.text(0.5,0.53,'by reducing obstacles with convex hulls',ha='center',fontsize=24,color=C['txt'])
    fig.text(0.5,0.46,'Phan Thành An, Trần Anh Dũng',ha='center',fontsize=17,color=C['txt'])
    fig.text(0.5,0.38,'Example on a real urban scene: 51 building outlines, inflated by a safety radius r = 3 m',ha='center',fontsize=16,color='#5f6368')
    fig.text(0.5,0.32,'Supplementary video S1',ha='center',fontsize=14,color='#5f6368')
    img=grab(fig); plt.close(fig); return img
def sc_obstacles(k):          # k in [0,1]
    fig,ax,tx=newfig(); base(ax,obs_alpha=ease(2*k)); endpoints(ax,ease(2*k-0.8))
    panel(tx,'Step 1 of 6','Obstacles and query',
          ['Each building outline is inflated by r = 3 m;','overlapping outlines are merged.','',
           '51 outlines  ->  %d obstacles,'%STATS['m'],'%d polygon corners (526 vertices)'%STATS['nv'],'','Start s and target t lie in the free space F.'])
    legend(tx,[('patch',C['obs'],'obstacle'),('dot',C['txt'],'s (square), t (triangle)')])
    img=grab(fig); plt.close(fig); return img
HORD=np.argsort([-K.area for K in H])
def sc_hulls(k):
    fig,ax,tx=newfig(); base(ax); endpoints(ax)
    m=int(np.ceil(ease(k)*len(H)))
    if m: ax.add_patch(PathPatch(patches([H[i] for i in HORD[:m]]),fc='none',ec=C['hull'],lw=1.2,ls=(0,(4,2.5))))
    panel(tx,'Step 2 of 6','Clusters',
          ['Obstacles whose hulls meet are merged,','and hulls are recomputed, until all','cluster hulls are pairwise disjoint.','',
           '%d obstacles  ->  %d clusters'%(STATS['m'],STATS['k']),'(Proposition 2)'])
    legend(tx,[('patch',C['obs'],'obstacle'),('dash',C['hull'],'cluster hull')])
    img=grab(fig); plt.close(fig); return img
def sc_pockets(k):
    fig,ax,tx=newfig()
    a=ease(2*k); b=ease(2*k-1)    # first show pockets and gates, then fill one-gate pockets
    if b<=0:
        base(ax,hulls=1.0,pockets=a); gates(ax,a)
    else:
        base(ax,hulls=1.0,pockets=1.0); gates(ax,1.0)
        filled=[r['poly'] for r in REG if r['nedges']<=1]
        ax.add_patch(PathPatch(patches(filled),fc='#9aa0a6',ec='none',alpha=b,zorder=4))
    endpoints(ax)
    panel(tx,'Step 3 of 6','Pockets and gates',
          ['A pocket is a component of hull minus','obstacles; its gates are the pieces of','the hull boundary it touches.','',
           'no gate: %d    one gate: %d    two or more: %d'%tuple(STATS['pockets']),'',
           'Pockets whose gates lie on one hull edge' if b>0 else 'A shortest path between points outside',
           'are filled; the others are kept (Thm 1).' if b>0 else 'a one-gate pocket never enters it (Lemma 4).'])
    legend(tx,[('patch',C['fill'],'gates on one hull edge (here: <= 1 gate)'),('patch',C['kept'],'gates on two hull edges (kept)'),('line',C['gate'],'gate'),('patch','#9aa0a6','filled pocket')],y0=0.24)
    img=grab(fig); plt.close(fig); return img
def sc_nodes(k):
    fig,ax,tx=newfig(); base(ax,ostar=True); endpoints(ax)
    a=ease(1-2*k); b=ease(2*k-1)
    PF=gF['P']; PSn=gS['P']
    keep=np.array([np.min(np.linalg.norm(PSn-p,axis=1))<1e-6 for p in PF])
    ax.plot(PF[~keep,0],PF[~keep,1],'o',color=C['path'],ms=4.5,alpha=max(a,0.0),zorder=8)
    ax.plot(PF[keep,0],PF[keep,1],'o',color=C['set'],ms=4.5,zorder=9)
    extra=np.array([p for p in PSn if np.min(np.linalg.norm(PF-p,axis=1))>1e-6]).reshape(-1,2)
    if len(extra): ax.plot(extra[:,0],extra[:,1],'o',color=C['set'],ms=4.5,alpha=b,zorder=9)
    panel(tx,'Step 4 of 6','Reduced node set',
          ['Only convex vertices can be interior','vertices of a shortest path (Lemma 1).','',
           'convex vertices of F:  %d'%STATS['NF'],'nodes N* of F*:  %d  (Theorem 2)'%STATS['NS'],'',
           'Vertices inside filled pockets drop out;','hull vertices may enter.'])
    legend(tx,[('dot',C['set'],'node kept in N*'),('dot',C['path'],'vertex removed')])
    img=grab(fig); plt.close(fig); return img
EORD=np.argsort(np.linalg.norm(gS['P'][gS['I']]-gS['P'][gS['J']],axis=1))
def sc_graph(k):
    fig,ax,tx=newfig(); base(ax,ostar=True)
    m=int(ease(k)*len(EORD)); I=gS['I'][EORD[:m]]; J=gS['J'][EORD[:m]]
    ax.add_collection(LineCollection(np.stack([gS['P'][I],gS['P'][J]],1),colors=C['graph'],linewidths=0.7,zorder=3))
    ax.plot(gS['P'][:,0],gS['P'][:,1],'o',color=C['set'],ms=3.5,zorder=9); endpoints(ax)
    panel(tx,'Step 5 of 6','Reduced visibility graph',
          ['Edges join mutually visible nodes and','satisfy the tangency condition.','',
           'graph on F:   %d nodes, %d edges'%(STATS['NF'],STATS['EF']),'graph on F*:  %d nodes, %d edges'%(STATS['NS'],STATS['ES']),'',
           'Built once; s and t are joined to the','nodes they see at query time.'])
    legend(tx,[('line',C['graph'],'visibility edge'),('dot',C['set'],'node')])
    img=grab(fig); plt.close(fig); return img
def sc_dijkstra(k):
    fig,ax,tx=newfig(); base(ax,ostar=True)
    I=gS['I'];J=gS['J']
    ax.add_collection(LineCollection(np.stack([gS['P'][I],gS['P'][J]],1),colors=C['graph'],linewidths=0.5,alpha=0.6,zorder=3))
    m=max(1,int(np.ceil(ease(k)*len(order)))); setn=order[:m]
    tree=[(allp[pred[u]],allp[u]) for u in setn if pred[u]>=0]
    if tree: ax.add_collection(LineCollection(tree,colors=C['set'],linewidths=1.3,zorder=5))
    S=np.array([allp[u] for u in setn]); ax.plot(S[:,0],S[:,1],'o',color=C['set'],ms=4.5,zorder=9)
    radius=dist[order[m-1]]
    if m<len(order):
        fr=[v for u in setn for v,_ in adj[u] if not done[v] or v not in setn]
        fr=[v for v in set(fr) if v not in set(setn)]
        if fr: ax.plot(allp[fr,0],allp[fr,1],'o',mfc='w',mec=C['set'],ms=5,zorder=8)
    endpoints(ax)
    panel(tx,'Step 6 of 6','Dijkstra search from s',
          ['Nodes are settled in order of their','distance from s.','',
           'settled: %d of %d nodes'%(m,STATS['NS']+2),'current distance: %.1f m'%(radius*MPP),'',
           'The search stops when t is settled.'])
    legend(tx,[('line',C['set'],'shortest-path tree'),('dot',C['set'],'settled node')])
    img=grab(fig); plt.close(fig); return img
def sc_result(k,phase):
    fig,ax,tx=newfig(); base(ax,ostar=(phase<2),obs_alpha=1.0)
    if phase==2:
        ax.add_patch(PathPatch(patches(H),fc='#9aa0a6',ec=C['edge'],lw=0.6,alpha=0.55))
    L=len(pathD); seg=ease(k)*(L-1) if phase==0 else L-1
    i=int(seg); pts=list(pathD[:i+1])
    if i<L-1: pts.append(pathD[i]+(seg-i)*(pathD[i+1]-pathD[i]))
    pts=np.array(pts)
    if phase==2: ax.plot(pN[:,0],pN[:,1],'-',color=C['set'],lw=2.4,zorder=10)
    ax.plot(pts[:,0],pts[:,1],'-',color=C['path'],lw=3.2,zorder=11)
    if phase==1: ax.plot(pF[:,0],pF[:,1],'--',color='k',lw=1.2,zorder=12)
    endpoints(ax)
    if phase==0:
        panel(tx,'Result','Shortest path in F*',['Length:  %.2f m'%STATS['LS'],'','It runs through kept pockets, which','are never filled.'])
        legend(tx,[('line',C['path'],'shortest path in F*')])
    elif phase==1:
        panel(tx,'Check','Same as on the full graph',['Full visibility graph on F:  %.2f m'%STATS['LF'],'Reduced graph on F*:        %.2f m'%STATS['LS'],'',
              'The reduction is exact (Theorem 1):','the dashed path coincides.'])
        legend(tx,[('line',C['path'],'path in F* (reduced graph)'),('dash','k','path in F (full graph)')])
    else:
        panel(tx,'Comparison','Filling every pocket',['If all pockets are filled (plain hulls),','the alleys between buildings close.','',
              'hull-only path:  %.2f m'%STATS['LN'],'exact path:        %.2f m'%STATS['LS'],'difference:         %.2f m'%(STATS['LN']-STATS['LS'])])
        legend(tx,[('line',C['set'],'path around plain hulls'),('line',C['path'],'exact shortest path')])
    img=grab(fig); plt.close(fig); return img
def sc_end():
    fig=plt.figure(figsize=(W/100,Hh/100),dpi=100,facecolor=C['bg'])
    fig.text(0.5,0.72,'Summary of the example (r = 3 m)',ha='center',fontsize=26,fontweight='bold',color=C['txt'])
    rows=[('obstacles / polygon corners','%d / %d'%(STATS['m'],STATS['nv'])),('clusters','%d'%STATS['k']),
          ('pockets with 0 / 1 / >=2 gates','%d / %d / %d'%tuple(STATS['pockets'])),
          ('graph on F (convex vertices)','%d nodes, %d edges'%(STATS['NF'],STATS['EF'])),
          ('graph on F* (reduced)','%d nodes, %d edges'%(STATS['NS'],STATS['ES'])),
          ('shortest path, F and F*','%.2f m'%STATS['LS']),('path around plain hulls','%.2f m'%STATS['LN'])]
    for i,(a,b) in enumerate(rows):
        y=0.6-i*0.065; fig.text(0.24,y,a,fontsize=17,color=C['txt']); fig.text(0.62,y,b,fontsize=17,color=C['txt'],fontweight='bold')
    img=grab(fig); plt.close(fig); return img
def anim(name,fn,dur,hold_end=0.0,fi=0.4,fo=0.0,**kw):
    N=int(round(dur*FPS)); Nh=int(round(hold_end*FPS)); e=Enc(name,fi,fo,(N+Nh)/FPS)
    last=None
    for f in range(N):
        last=fn(f/(N-1),**kw); e.put(last)
    for _ in range(Nh): e.put(last)
    e.close()
if __name__=='__main__':
    mode=sys.argv[1]
    os.makedirs('frames',exist_ok=True); os.makedirs('scenes',exist_ok=True)
    import json; json.dump(STATS,open('stats.json','w'),indent=1)
    if mode=='redo0110':
        anim('scenes/01.mp4',sc_obstacles,3.0,hold_end=3.0); still('scenes/10.mp4',sc_end(),6.0,0.5,0.8)
        subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-safe','0','-i','scenes/list.txt','-c','copy','-movflags','+faststart','video_S1.part.mp4'],check=True)
        os.replace('video_S1.part.mp4','video_S1_shortest_path_urban.mp4')
    elif mode=='redo03':
        anim('scenes/03.mp4',sc_pockets,6.0,hold_end=3.0)
        subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-safe','0','-i','scenes/list.txt','-c','copy','-movflags','+faststart','video_S1.part.mp4'],check=True)
        os.replace('video_S1.part.mp4','video_S1_shortest_path_urban.mp4')
    elif mode=='redo00':
        still('scenes/00.mp4',sc_title(),4.0,0.6,0.5)
        subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-safe','0','-i','scenes/list.txt','-c','copy','-movflags','+faststart','video_S1.part.mp4'],check=True)
        os.replace('video_S1.part.mp4','video_S1_shortest_path_urban.mp4')
    elif mode=='redo01':
        still('scenes/00.mp4',sc_title(),4.0,0.6,0.5); anim('scenes/01.mp4',sc_obstacles,3.0,hold_end=3.0)
        subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-safe','0','-i','scenes/list.txt','-c','copy','-movflags','+faststart','video_S1.part.mp4'],check=True)
        os.replace('video_S1.part.mp4','video_S1_shortest_path_urban.mp4')
    elif mode=='preview':
        from PIL import Image
        for nm,img in [('t',sc_title()),('1',sc_obstacles(1)),('2',sc_hulls(1)),('3a',sc_pockets(0.45)),('3b',sc_pockets(1)),('4',sc_nodes(0.4)),('5',sc_graph(1)),
                       ('6',sc_dijkstra(0.6)),('7a',sc_result(1,0)),('7b',sc_result(1,1)),('7c',sc_result(1,2)),('8',sc_end())]:
            Image.fromarray(img).save('frames/%s.png'%nm)
    else:
        still('scenes/00.mp4',sc_title(),4.0,0.6,0.5)
        anim('scenes/01.mp4',sc_obstacles,3.0,hold_end=3.0)
        anim('scenes/02.mp4',sc_hulls,3.5,hold_end=3.5)
        anim('scenes/03.mp4',sc_pockets,6.0,hold_end=3.0)
        anim('scenes/04.mp4',sc_nodes,3.0,hold_end=3.5)
        anim('scenes/05.mp4',sc_graph,3.5,hold_end=3.0)
        anim('scenes/06.mp4',sc_dijkstra,9.0,hold_end=1.5)
        anim('scenes/07.mp4',sc_result,2.5,hold_end=3.0,phase=0)
        still('scenes/08.mp4',sc_result(1,1),5.0,0.4,0.0)
        still('scenes/09.mp4',sc_result(1,2),5.5,0.4,0.0)
        still('scenes/10.mp4',sc_end(),6.0,0.5,0.8)
        open('scenes/list.txt','w').write(''.join("file '%02d.mp4'\n"%i for i in range(11)))
        subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-safe','0','-i','scenes/list.txt','-c','copy','-movflags','+faststart','video_S1.part.mp4'],check=True)
        os.replace('video_S1.part.mp4','video_S1_shortest_path_urban.mp4')
