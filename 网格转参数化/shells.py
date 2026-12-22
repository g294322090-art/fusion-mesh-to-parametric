"""Separate actual mesh shells and try axis-aligned, editable reconstruction.
MM internally. Reference meshes never get silently patched or fitted.
"""
from collections import Counter, defaultdict
from itertools import product
from math import dist, floor, hypot, isfinite
from .core import cross3, minus, reconstruct

AXES={'X':(1,2,0),'Y':(2,0,1),'Z':(0,1,2)}
NEAR=tuple(product((-1,0,1),repeat=3))
def split_shells(coords, indices):
    if not coords or not indices or len(indices)%3 or len(indices)>120000:
        raise ValueError('请选择不超过 4 万三角面的网格')
    if any(len(p)!=3 or any(not isfinite(t) or abs(t)>1e6 for t in p) for p in coords):
        raise ValueError('网格坐标无效')
    if any(not isinstance(i,int) or i<0 or i>=len(coords) for i in indices):
        raise ValueError('网格索引无效')
    bounds=tuple((min(p[k] for p in coords),max(p[k] for p in coords)) for k in range(3))
    axis=max(range(3),key=lambda k: bounds[k][1]-bounds[k][0])
    eps=min(.0001,max(1e-8,(bounds[axis][1]-bounds[axis][0])*1e-7))
    buckets=defaultdict(list); verts=[]; remap=[]
    exact={}
    for p in coords:
        p=tuple(p)
        if p in exact: remap.append(exact[p]); continue
        b=tuple(floor(t/eps) for t in p)
        near=[]
        for dx,dy,dz in NEAR:
            for q in buckets.get((b[0]+dx,b[1]+dy,b[2]+dz),()):
                d=dist(verts[q],p)
                if d<=eps: near.append((d,q))
        if near: q=min(near)[1]
        else:
            q=len(verts); verts.append(p); buckets[b].append(q)
        remap.append(q); exact[p]=q
    faces=[]; seen=set(); edges=defaultdict(list); duplicates=degenerate=0
    for i in range(0,len(indices),3):
        f=tuple(remap[j] for j in indices[i:i+3]); key=tuple(sorted(f))
        if len(set(f))<3: degenerate+=1; continue
        a,b,c=(verts[j] for j in f)
        if hypot(*cross3(minus(b,a),minus(c,a)))<1e-17: degenerate+=1; continue
        if key in seen: duplicates+=1; continue
        seen.add(key); q=len(faces); faces.append(f)
        for a,b in zip(f,f[1:]+f[:1]):edges[tuple(sorted((a,b)))].append((q,a<b))
    if not faces: raise ValueError('未找到有效三角面')
    parent=list(range(len(faces)))
    def root(i):
        while i!=parent[i]:
            parent[i]=parent[parent[i]];i=parent[i]
        return i
    # Join all faces sharing an edge, even around non-manifold decoration;
    # diagnostics retain the defect. Point-only contact does not merge shells.
    for adj in edges.values():
        for a,_ in adj[1:]: parent[root(a)]=root(adj[0][0])
    groups=defaultdict(list); diag=defaultdict(Counter)
    for i,f in enumerate(faces): groups[root(i)].append(f)
    for adj in edges.values():
        d=diag[root(adj[0][0])]
        if len(adj)==1:d['open']+=1
        elif len(adj)>2:d['nonmanifold']+=1
        elif adj[0][1]==adj[1][1]:d['orientation']+=1
    shells=[]
    for j,fs in groups.items():
        ids=sorted({i for f in fs for i in f}); rem={g:i for i,g in enumerate(ids)}
        p=[verts[i] for i in ids]; is_=[rem[i] for f in fs for i in f]
        bounds_=tuple((min(a[k] for a in p),max(a[k] for a in p)) for k in range(3))
        shells.append(dict(points=p,indices=is_,bounds=bounds_,triangles=len(fs),issues=dict(diag[j])))
    shells.sort(key=lambda s:(sum(s['bounds'][axis])/2,-s['triangles']))
    if len(shells)>50:raise ValueError('检测到超过 50 个壳体；请先检查大量游离碎片。不会自动删除。')
    return shells,dict(axis='XYZ'[axis],duplicates=duplicates,degenerate=degenerate,weld=eps,original=len(indices)//3)

def plan_shell(s,tol,axis='自动'):
    if s['issues']:
        return None,'边界 %d，非流形边 %d，方向冲突 %d；保留为网格' % tuple(s['issues'].get(k,0) for k in ('open','nonmanifold','orientation'))
    dims=[hi-lo for lo,hi in s['bounds']]
    order=[axis] if axis in AXES else sorted(AXES,key=lambda k:-dims['XYZ'.index(k)])
    errors=[]
    for key in order:
        axes=AXES[key]
        pts=[tuple(x[i] for i in axes) for x in s['points']]
        try: p=reconstruct(pts,s['indices'],tol)
        except ValueError as stepped:
            try:p=constant_extrusion(pts,s['indices'],tol)
            except ValueError as e:errors.append(key+': '+str(stepped)+' / '+str(e));continue
        return dict(p,axis=key,axis_ids=axes),None
    return None,'；'.join(errors)

def cut_plan(plan, cuts, tol):
    """Split an axis-aligned validated solid plan without filling existing voids.
    Not used for unresolved or sloped meshes. Positions measured in model mm.
    """
    if not cuts: return [plan]
    lo=plan['layers'][0][0];hi=plan['layers'][-1][1]
    bounds=[lo,*sorted(cuts),hi]; minimum=max(.01,tol/10)
    if any(not isfinite(a) for a in bounds) or any(b-a<=minimum for a,b in zip(bounds,bounds[1:])):
        raise ValueError('切面必须在该实体内部、彼此分开，且不要贴紧端面')
    from .core import fitted_area
    out=[]
    for a,b in zip(bounds,bounds[1:]):
        layers=[(max(a,l),min(b,h),rs) for l,h,rs in plan['layers'] if max(a,l)<min(b,h)]
        regions=[(max(a,l),min(b,h),rs) for l,h,rs in plan['regions'] if max(a,l)<min(b,h)]
        volume=sum((h-l)*sum(fitted_area(r[0])-sum(map(fitted_area,r[1:])) for r in rs) for l,h,rs in regions)
        if not volume>0:raise ValueError('切割区间没有实料')
        out.append(dict(plan,layers=layers,regions=regions,fitted_volume=volume))
    if abs(sum(p['fitted_volume'] for p in out)-plan['fitted_volume'])>max(1e-7,1e-9*plan['fitted_volume']):
        raise ValueError('分件前后体积不符')
    return out

def constant_extrusion(coords, indices, tol):
    """Permit intermediate tessellation seams, not a change of section."""
    from .core import minus, cross3, crossing_loops, stabilize_ring, nest, fitted_area
    from .chain import fit_chain, flattened, area
    from math import fsum, hypot
    lo=min(p[2] for p in coords);hi=max(p[2] for p in coords)
    ep=min(tol*.01,.0003)
    if hi-lo<=.01:raise ValueError('拉伸太短')
    faces=[tuple(indices[i:i+3]) for i in range(0,len(indices),3)]
    for f in faces:
        a,b,c=[coords[j] for j in f];n=cross3(minus(b,a),minus(c,a));len_n=hypot(*n)
        hs=[a[2],b[2],c[2]]
        if len_n<1e-12:raise ValueError('薄片三角形')
        if max(hs)-min(hs)<=ep:
            if min(abs(hs[0]-lo),abs(hs[0]-hi))>ep:raise ValueError('轴向中间存在平台')
        elif abs(n[2])/len_n>1e-5:raise ValueError('存在斜壁或变截面')
    levels=[lo]
    for x in sorted({v[2] for v in coords}):
        if x-levels[-1]>ep:levels.append(x)
    if len(levels)>30:raise ValueError('轴向层过多')
    def ds(p,a,b):
        x,y=minus(p,a);u,v=minus(b,a);m=u*u+v*v
        h=max(0.,min(1.,(x*u+y*v)/m)) if m else 0.
        return hypot(x-h*u,y-h*v)
    sections=[]
    for a,b in zip(levels,levels[1:]):
        rings=crossing_loops(coords,faces,(a+b)/2)
        # Drop collinear vertices for profile comparison; section geometry stays unchanged.
        rings=[stabilize_ring(r) for r in rings]
        if any(len(r)>1000 for r in rings):raise ValueError('截面点过密')
        sections.append(sorted(rings,key=lambda r:(-abs(area(r)),min(r))))
    loops=sections[0]; before=nest(loops)
    for sec in sections[1:]:
        if len(loops)!=len(sec) or nest(sec)!=before:raise ValueError('不同截面实料拓扑不一致')
        for a,b in zip(loops,sec):
            for src,dst in ((a,b),(b,a)):
                if any(min(ds(p,q,r) for q,r in zip(dst,dst[1:]))>ep for p in src[:-1]):
                    raise ValueError('检测到沿长度变化的轮廓')
    rawarea=sum((-1 if d%2 else 1)*abs(area(r)) for r,(d,_) in zip(loops,before))
    base=coords[faces[0][0]]
    meshvol=abs(fsum(sum(x*y for x,y in zip(u,cross3(v,w)))/6 for u,v,w in
        ((minus(coords[a],base),minus(coords[b],base),minus(coords[c],base)) for a,b,c in faces)))
    if rawarea<=0 or abs(meshvol-rawarea*(hi-lo))>max(.0001,meshvol*2e-5):
        raise ValueError('截面外推体积与源网格不符')
    if sum(d%2==0 for d,_ in before)!=1:raise ValueError('单壳有多个实料岛')
    pieces=[fit_chain(r,True,tol*.9,corner_deg=30,max_pieces=110)[0] for r in loops]
    if nest([flattened(p,tol/100) for p in pieces])!=before:raise ValueError('拟合改变孔拓扑')
    err=max(p.error for ps in pieces for p in ps)+ep
    if err>tol:raise ValueError('轮廓误差过大')
    v=(hi-lo)*sum((-1 if d%2 else 1)*fitted_area(s) for s,(d,_) in zip(pieces,before))
    return dict(layers=[(lo,hi,pieces)],regions=[(lo,hi,[pieces])],error=err,
        triangles=len(faces),pieces=sum(map(len,pieces)),raw_volume=meshvol,fitted_volume=v)
