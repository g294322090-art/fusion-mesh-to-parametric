"""Geometry gates for reversible local planar repair (lengths in mm)."""
from collections import defaultdict
from itertools import combinations, product
from math import fsum, hypot, isfinite, sqrt
from .core import cross3, minus, inside, intersects, area

def dot(a,b):return sum(x*y for x,y in zip(a,b))
def unit(a):
    n=hypot(*a)
    if n<=1e-16:raise ValueError('零面积面或无效切面')
    return tuple(x/n for x in a)
def face_edges(loops):
    for r in loops:
        yield from zip(r,r[1:]+r[:1])
def topology(faces):
    e=defaultdict(list)
    for loops in faces:
        for a,b in face_edges(loops):
            e[min(a,b),max(a,b)].append((a,b))
    return e
def good(v):return len(v)==2 and v[0]==v[1][::-1]
def rings_from_edges(es):
    g={a:b for a,b in es}
    if len(g)!=len(es) or set(g)!=set(g.values()):
        raise ValueError('修补边界有分叉或断口，不自动封口')
    loops=[]
    while g:
        start=min(g);i=start;loop=[]
        while i in g:
            loop.append(i);i=g.pop(i)
        if i!=start or len(loop)<3:raise ValueError('修补边界无法闭合')
        loops.append(tuple(loop))
    return loops

def planar_rings(loops, project):
    p=[[project(k) for k in r] for r in loops]
    # X sweep verifies self-crossing and ring-to-ring contact, preserving every
    # trim vertex; no smoothing or reinterpretation of an engraving.
    segments=[]
    for j,r in enumerate(p):
        if abs(area(r+r[:1]))<1e-10:raise ValueError('修补环面积过小')
        for k,(a,b) in enumerate(zip(r,r[1:]+r[:1])):
            segments.append((min(a[0],b[0]),max(a[0],b[0]),j,k,a,b))
    active=[]
    for lo,hi,j,k,a,b in sorted(segments):
        active=[s for s in active if s[1]+1e-8>=lo]
        for _,_,j2,k2,c,d in active:
            if j==j2 and (k-k2)%len(p[j]) in (1,len(p[j])-1):continue
            if intersects(a,b,c,d,1e-10):raise ValueError('修补轮廓相交或自交，不自动封口')
        active.append((lo,hi,j,k,a,b))
    masks=[tuple(j for j,r in enumerate(p) if i!=j and inside(q[0],r+r[:1])) for i,q in enumerate(p)]
    par=[max(m,key=lambda j:len(masks[j])) if m else -1 for m in masks]
    if sum(len(m)%2==0 for m in masks)!=1:
        raise ValueError('修补需要多个实料岛，超出本版自动范围')
    outer=masks.index(())
    if any(j!=outer and par[j]!=outer for j in range(len(loops))):
        raise ValueError('修补环多重嵌套，需人工核对')
    out=[loops[outer]]+[r for j,r in enumerate(loops) if j!=outer]
    signs=[area([project(k) for k in r+r[:1]])>0 for r in out]
    if any(x==signs[0] for x in signs[1:]):raise ValueError('修补外圈和内圈方向不一致')
    return out

def face_normal(points,r):
    o=points[r[0]]
    n=[0.,0.,0.]
    for a,b in zip(r[1:-1],r[2:]):
        x=cross3(minus(points[a],o),minus(points[b],o))
        for j in range(3):n[j]+=x[j]
    return unit(n)

def prepare_closed(shell):
    pts=shell['points']; ii=shell['indices']
    fs=[(tuple(ii[k:k+3]),) for k in range(0,len(ii),3)]
    edges=topology(fs);bad=[e for e,v in edges.items() if not good(v)]
    repairs=[]
    if bad:
        # Only rebuild a coplanar exterior region containing every defective edge.
        # If initial topology is actually ambiguous, stop without changing the source.
        ids={k for e in bad for k in e}
        bounds=shell['bounds']
        valid=[]
        for ax in range(3):
            for v in bounds[ax]:
                if all(abs(pts[k][ax]-v)<=1e-7 for k in ids):valid.append((ax,v))
        if len(valid)!=1:raise ValueError('缺陷不在唯一外端平面，不自动修复')
        ax,h=valid[0]
        walls=[r for r in fs if not all(abs(pts[k][ax]-h)<=1e-7 for k in r[0])]
        post=topology(walls)
        border=[v[0][::-1] for v in post.values() if len(v)==1]
        if not border or any(len(v)>1 and not good(v) for v in post.values()) or any(
                abs(pts[i][ax]-h)>1e-7 for e in border for i in e):
            raise ValueError('除去破损端面后仍有其他漏边或叠面')
        order=[k for k in range(3) if k!=ax]
        patch=tuple(planar_rings(rings_from_edges(border),lambda i:tuple(pts[i][k] for k in order)))
        repairs.append(dict(axis='XYZ'[ax],at=h,removed=len(fs)-len(walls),holes=len(patch)-1))
        fs=walls+[patch]
        if not all(map(good,topology(fs).values())):raise ValueError('修复后不是双面共边')
    origin=pts[fs[0][0][0]]
    vol=fsum(dot(minus(pts[r[0]],origin),cross3(minus(pts[a],origin),minus(pts[b],origin)))/6
             for loops in fs for r in loops for a,b in zip(r[1:-1],r[2:]))
    if not isfinite(vol) or abs(vol)<1e-8:raise ValueError('封闭体积为零或无效')
    if vol<0:fs=[tuple(tuple(reversed(r)) for r in loops) for loops in fs];vol=-vol
    return dict(points=pts,faces=fs,volume=vol,repairs=repairs,bounds=shell['bounds'])

def slab_boxes(bounds,n,cut_offsets,tol=.05):
    """Right-handed oriented mask boxes; parameters in model mm."""
    n=unit(n)
    if not 1<=len(cut_offsets)<=2 or not all(map(isfinite,cut_offsets)):
        raise ValueError('需要 1 或 2 个有限的切面位置')
    ref=tuple(float(i==min(range(3),key=lambda i:abs(n[i]))) for i in range(3))
    u=unit(cross3(ref,n));v=cross3(n,u)
    corners=list(product(*bounds))
    ranges=[(min(dot(p,w) for p in corners),max(dot(p,w) for p in corners)) for w in (u,v,n)]
    (ulo,uhi),(vlo,vhi),(lo,hi)=ranges
    eps=max(.02,tol/2)
    cuts=sorted(cut_offsets)
    if any(b-a<=eps for a,b in zip([lo]+cuts,cuts+[hi])):
        raise ValueError('切面需位于实体内，与相邻切面及外缘保持距离')
    pad=max(1,hi-lo,uhi-ulo,vhi-vlo)*.05+.1
    positions=[lo-pad]+cuts+[hi+pad]
    masks=[]
    for a,b in zip(positions,positions[1:]):
        xyz=tuple(u[k]*(ulo+uhi)/2+v[k]*(vlo+vhi)/2+n[k]*(a+b)/2 for k in range(3))
        masks.append((xyz,u,v,uhi-ulo+2*pad,vhi-vlo+2*pad,b-a))
    return masks
