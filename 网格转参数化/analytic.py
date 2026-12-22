from math import hypot, atan2, pi, isfinite
from collections import defaultdict
from .fit import arc, Piece, dist
from .shells import split_shells, plan_shell
from .relief import plan_relief
from .cylinder import detect as plan_cylinder
from .curve_guard import guard

def sizing(points, reference):
    dims=tuple(max(p[k] for p in points)-min(p[k] for p in points) for k in range(3))
    if not all(isfinite(t) and t>=0 for t in dims) or max(dims)<=0: raise ValueError('网格尺寸无效')
    factor=1.0 if reference is None else reference/max(dims)
    if not isfinite(factor) or not .001 <= factor <= 1000: raise ValueError('尺寸比例超出安全范围')
    return dims,factor

def conform_edges(sh):
    # Normalize T-junctions by subdividing existing triangles only.
    # It inserts no surface over a gap; closure is checked again after.
    pts=list(sh['points']); raw=sh['indices']
    fs=[tuple(raw[i:i+3]) for i in range(0,len(raw),3)]
    incidence=defaultdict(list)
    for i,f in enumerate(fs):
        for a,b in zip(f,f[1:]+f[:1]):incidence[tuple(sorted((a,b)))].append(i)
    boundary={e for e,owners in incidence.items() if len(owners)==1}
    if len(boundary)>300:raise ValueError('开放边太多，不重建')
    candidates={k for e in boundary for k in e}; split={}
    for a,b in boundary:
        pa,pb=pts[a],pts[b];d=tuple(y-x for x,y in zip(pa,pb));ss=sum(x*x for x in d)
        found=[]
        for c in candidates-{a,b}:
            p=pts[c];t=sum((x-y)*z for x,y,z in zip(p,pa,d))/ss
            if 1e-7<t<1-1e-7 and sum((x-y-t*z)**2 for x,y,z in zip(p,pa,d))<=3e-5**2:found.append((t,c))
        if found:split[a,b]=[c for _,c in sorted(found)]
    if not split:raise ValueError('开放网格；未发现可严格对齐的 T 接缝')
    fixed=[]
    for f in fs:
        ring=[]
        for a,b in zip(f,f[1:]+f[:1]):
            ring.append(a)
            ring.extend(split.get((a,b),[]) if a<b else reversed(split.get((b,a),[])))
        if len(ring)==3:fixed.extend(f);continue
        v=len(pts);pts.append(tuple(sum(pts[z][k] for z in f)/3 for k in range(3)))
        # Ear fan from a true interior point in the existing triangle.
        for a,b in zip(ring,ring[1:]+ring[:1]):fixed.extend((v,a,b))
    return dict(sh,points=pts,indices=fixed,issues={})

def orient_shell(sh):
    issues=sh['issues']
    if issues.get('nonmanifold'):raise ValueError('非流形；不自动补洞')
    if issues.get('open'):sh=conform_edges(sh)
    source=sh['indices']
    fs=[tuple(source[k:k+3]) for k in range(0,len(source),3)]
    edges=defaultdict(list)
    for j,f in enumerate(fs):
        for a,b in zip(f,f[1:]+f[:1]): edges[tuple(sorted((a,b)))].append((j,a<b))
    adj=defaultdict(list)
    for pair in edges.values():
        if len(pair)!=2: raise ValueError('不能核实壳体闭合')
        (a,x),(b,y)=pair; adj[a].append((b,x==y)); adj[b].append((a,x==y))
    flip={0:False}; stack=[0]
    while stack:
        i=stack.pop()
        for j,d in adj[i]:
            value=flip[i]^d
            if j in flip:
                if flip[j]!=value: raise ValueError('网格不可一致定向')
            else: flip[j]=value; stack.append(j)
    if len(flip)!=len(fs):raise ValueError('壳体连接不完整')
    return dict(sh,issues={},indices=[j for i,f in enumerate(fs) for j in (f[::-1] if flip[i] else f)])

def true_circle(pieces,tol):
    if len(pieces)<2 or any(p.kind!='arc' for p in pieces):return None
    first=pieces[0]; r=dist(first.start,first.center)
    if r<=tol*4 or abs(abs(sum(p.sweep for p in pieces))-2*pi)>.02:return None
    if any(p.sweep*first.sweep<=0 or dist(p.center,first.center)+abs(dist(p.start,p.center)-r)>tol*.1 for p in pieces):return None
    if any(dist(p.center,first.center)+abs(dist(p.start,p.center)-r)+p.error>tol for p in pieces):return None
    return Piece('circle',first.start,first.start,None,first.center,first.sweep, max(dist(p.center,first.center)+abs(dist(p.start,p.center)-r)+p.error for p in pieces))

def analyze(points,indices,reference=None,advanced=None):
    dims,factor=sizing(points,reference)
    scaled=[tuple(x*factor for x in p) for p in points]
    tol=advanced if advanced is not None else .05
    if not .005<=tol<=.5:raise ValueError('容差必须在 0.005 到 0.50 mm')
    shells,info=split_shells(scaled,indices)
    jobs=[]
    for i,s in enumerate(shells,1):
        try:
            sh=orient_shell(s)
            plan,note=plan_shell(sh,tol)
            if plan is None:
                try:plan=plan_relief(sh,tol)
                except ValueError as relief_error:
                    try:fit=plan_cylinder(sh,tol)
                    except ValueError:
                        raise relief_error
                    jobs.append((i,fit,None))
                    continue
            upgraded=[]
            for lo,hi,regions in plan['regions']:
                upgraded.append((lo,hi,[[([c] if (c:=true_circle(ring,tol)) else ring) for ring in rings] for rings in regions]))
            blocked=guard(upgraded,tol)
            if blocked:
                hint,err=blocked
                jobs.append((i,None,'曲线保真拦截：%s，直弦与候选解析曲线偏差约 %.4f mm，超出 %.4f mm；不以短折线代替，不生成。'%(hint,err,tol)))
                continue
            # Include the allowed coplanar T-edge normalization displacement in the report.
            repair=.00003 if s['issues'].get('open') else 0.
            circle_error=max((v.error for _,_,regions in upgraded for rings in regions for ring in rings for v in ring if v.kind=='circle'),default=0.)
            error=max(plan['error'],circle_error)+repair
            if error>tol:raise ValueError('拟合或已闭合接缝的误差估计超过容差')
            jobs.append((i,dict(plan,regions=upgraded,error=error,repaired=bool(repair),source_bounds=s['bounds']),None))
        except ValueError as err:jobs.append((i,None,str(err)))
    return dims,factor,tol,jobs

