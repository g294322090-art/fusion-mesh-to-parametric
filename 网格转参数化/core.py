"""Conservative reconstruction of closed XY-oriented, vertically stepped meshes.
Lengths at this API boundary are millimetres.
"""
from collections import defaultdict, Counter
from math import floor, hypot, isfinite, sin
from statistics import median
from .chain import fit_chain, flattened, area, simple_closed

def minus(a,b):
    return tuple(x-y for x,y in zip(a,b))

def cross3(a,b):
    return (a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0])

def inside(p, poly):
    x,y=p
    return sum((a[1]>y)!=(b[1]>y) and x < a[0]+(y-a[1])*(b[0]-a[0])/(b[1]-a[1])
               for a,b in zip(poly,poly[1:]))%2 == 1

def orient(a,b,c):
    return (b[0]-a[0])*(c[1]-a[1])-(b[1]-a[1])*(c[0]-a[0])

def intersects(a,b,c,d,e=1e-8):
    if any(max(a[k],b[k])+e<min(c[k],d[k]) or max(c[k],d[k])+e<min(a[k],b[k]) for k in (0,1)):
        return False
    x,y,z,w=orient(a,b,c),orient(a,b,d),orient(c,d,a),orient(c,d,b)
    return min(x,y)<=e and max(x,y)>=-e and min(z,w)<=e and max(z,w)>=-e

def nest(polys):
    if sum(len(p) for p in polys)>4500:
        raise ValueError('截面过密，请用较简洁的网格重试')
    for i,a in enumerate(polys):
        if not simple_closed(a):
            raise ValueError('截面自交或重叠')
        for b in polys[i+1:]:
            if any(intersects(p,q,r,s) for p,q in zip(a,a[1:]) for r,s in zip(b,b[1:])):
                raise ValueError('轮廓之间相切或交叉')
    contains=[tuple(j for j,b in enumerate(polys) if i!=j and inside(a[0],b))
              for i,a in enumerate(polys)]
    parents=[max(ps,key=lambda j:len(contains[j])) if ps else None for ps in contains]
    return tuple((len(ps), parent) for ps,parent in zip(contains,parents))

def material_regions(nesting):
    return [[i]+[j for j,(_,parent) in enumerate(nesting) if parent==i]
            for i,(depth,_) in enumerate(nesting) if depth%2==0]

def fitted_area(segs):
    x,y=segs[0].start
    a=0.0
    for p in segs:
        a+=(p.start[0]-x)*(p.end[1]-y)-(p.start[1]-y)*(p.end[0]-x)
        if p.kind=='arc':
            r=hypot(*minus(p.start,p.center))
            a+=r*r*(p.sweep-sin(p.sweep))
    return abs(a)/2

def crossing_loops(verts, faces, z):
    graph=defaultdict(set); points={}; used=set()
    for f in faces:
        edges=[]
        for i,j in zip(f,(f[1],f[2],f[0])):
            a,b=verts[i],verts[j]
            if (a[2]<z)==(b[2]<z):
                continue
            key=tuple(sorted((i,j)))
            if key not in points:
                u=(z-a[2])/(b[2]-a[2])
                points[key]=(a[0]+u*(b[0]-a[0]),a[1]+u*(b[1]-a[1]))
            edges.append(key)
        if not edges:
            continue
        if len(edges)!=2 or edges[0]==edges[1]:
            raise ValueError('截面三角关系不正常')
        a,b=edges
        pair=frozenset(edges)
        if pair in used:
            raise ValueError('截面有重复边')
        used.add(pair)
        graph[a].add(b);graph[b].add(a)
    if not graph or any(len(v)!=2 for v in graph.values()):
        raise ValueError('截面有断口、分叉或为空')
    loops=[]
    while graph:
        start=min(graph); cur=start; prev=None; path=[]
        while True:
            path.append(points[cur])
            nxt=min(graph[cur]) if prev is None else next(x for x in graph[cur] if x!=prev)
            prev,cur=cur,nxt
            if cur==start:
                break
            if len(path)>len(graph):
                raise ValueError('截面无法闭合')
        cur=start;prev=None
        while cur in graph:
            nxt=min(graph[cur]) if prev is None else next(x for x in graph[cur] if x!=prev)
            del graph[cur];prev,cur=cur,nxt
        if len(path)<3:
            raise ValueError('无效截面')
        loops.append(path+path[:1])
    return loops

def stabilize_ring(loop):
    vertices=loop[:-1]
    keep=[]
    for i,p in enumerate(vertices):
        a,b=vertices[i-1],vertices[(i+1)%len(vertices)]
        ax,ay=minus(p,a); bx,by=minus(b,p)
        if (ax*bx+ay*by)>0 and abs(ax*by-ay*bx)<=1e-10*hypot(ax,ay)*hypot(bx,by):
            continue
        keep.append(p)
    if len(keep)<3: return loop
    distances=[hypot(*minus(p,keep[(i+1)%len(keep)])) for i,p in enumerate(keep)]
    threshold=median(distances)*4
    longest=max(distances)
    first=distances.index(longest) if longest>threshold else 0
    keep=keep[first:]+keep[:first]
    out=[]
    for a,b in zip(keep,keep[1:]+keep[:1]):
        out.append(a)
        if hypot(*minus(a,b))>threshold:
            for t in (1/3,2/3):
                out.append(tuple((1-t)*x+t*y for x,y in zip(a,b)))
    return out+out[:1]

def reconstruct(coords, indices, tol=.05):
    if not isfinite(tol) or not .005<=tol<=.5:
        raise ValueError('拟合容差应为 0.005 至 0.50 mm')
    if not coords or not indices or len(indices)%3 or len(indices)>120000:
        raise ValueError('请选择一件不超过 4 万三角面的三角网格')
    eps=min(tol/50,.001)
    bins=defaultdict(list); verts=[]; remap=[]; weld=0.
    for p in coords:
        p=tuple(p)
        if len(p)!=3 or any(not isfinite(a) or abs(a)>1e6 for a in p):
            raise ValueError('坐标无效')
        k=tuple(floor(a/eps) for a in p); nearest=None
        for dx in (-1,0,1):
            for dy in (-1,0,1):
                for dz in (-1,0,1):
                    for n in bins.get((k[0]+dx,k[1]+dy,k[2]+dz),()):
                        gap=hypot(*minus(p,verts[n]))
                        if gap<=eps and (nearest is None or (gap,n)<nearest):
                            nearest=(gap,n)
        if nearest is None:
            n=len(verts);bins[k].append(n);verts.append(p)
        else:
            gap,n=nearest;weld=max(weld,gap)
        remap.append(n)
    if any(not isinstance(i,int) or i<0 or i>=len(coords) for i in indices):
        raise ValueError('三角面索引无效')
    faces=[]; unique=set(); edge_count=Counter(); directions=Counter(); flats=set()
    zvalues=sorted(set(v[2] for v in verts)); zmap={}; heights=[]
    start=0
    while start<len(zvalues):
        end=start+1
        while end<len(zvalues) and zvalues[end]-zvalues[start]<=eps:
            end+=1
        h=(zvalues[start]+zvalues[end-1])/2
        heights.append(h); zmap.update((z,h) for z in zvalues[start:end]);start=end
    zsnap=max(abs(v[2]-zmap[v[2]]) for v in verts)
    verts=[(x,y,zmap[z]) for x,y,z in verts]
    if len(heights)<2 or len(heights)>18:
        raise ValueError('厚度层过多或无厚度，首版仅支持水平面与直立壁')
    for i in range(0,len(indices),3):
        f=tuple(remap[j] for j in indices[i:i+3]); key=tuple(sorted(f))
        if len(set(f))!=3 or key in unique:
            raise ValueError('发现重复或退化三角面；请先修复网格')
        unique.add(key);faces.append(f)
        a,b,c=(verts[j] for j in f)
        n=cross3(minus(b,a),minus(c,a)); magnitude=hypot(*n)
        if magnitude<=eps*eps:
            raise ValueError('存在极小退化三角面')
        if a[2]==b[2]==c[2]:
            flats.add(a[2])
        elif abs(n[2])/magnitude>1e-5:
            raise ValueError('检测到斜壁、曲面倒圆或非 XY 对齐；不会把它硬转成直壁')
        for j,k in zip(f,(f[1],f[2],f[0])):
            edge=tuple(sorted((j,k)));edge_count[edge]+=1;directions[edge]+=1 if j<k else -1
    if any(n!=2 or directions[e]!=0 for e,n in edge_count.items()):
        raise ValueError('网格不密闭、方向不一致或有非流形边；不自动补洞')
    if not set(heights)<=flats:
        raise ValueError('网格高度线不能全部对应水平面；首版不推测这些高度')
    layers=[];region_layers=[];err=0.;outcount=0;section_volume=0.; fitted_volume=0.
    for lo,hi in zip(heights,heights[1:]):
        if hi-lo<=max(eps*10,.01):
            raise ValueError('存在过薄的层，请检查 STL 尺寸')
        loops=[stabilize_ring(loop) for loop in crossing_loops(verts,faces,(lo+hi)/2)]
        before=nest(loops)
        regions=material_regions(before)
        if not layers and len(regions)!=1:
            raise ValueError('底层有多个孤岛；此版只重建一体式底板')
        section_volume+=(hi-lo)*sum((1 if d%2==0 else -1)*abs(area(loop)) for loop,(d,_) in zip(loops,before))
        pieces=[]
        for loop in loops:
            segs,_=fit_chain(loop,True,tol*.90,corner_deg=30,max_pieces=80)
            err=max(err,max(p.error for p in segs));outcount+=len(segs);pieces.append(segs)
        if outcount>320:
            raise ValueError('三角轮廓无法安全简化成少量标准线弧；不生成复杂碎面')
        approx=[flattened(segs,tol/100) for segs in pieces]
        if nest(approx)!=before:
            raise ValueError('拟合后孔或边界的拓扑改变，调小容差后重试')
        order=sorted(range(len(before)),key=lambda j:before[j][0])
        layers.append((lo,hi,[pieces[j] for j in order]))
        region_layers.append((lo,hi,[[pieces[j] for j in ids] for ids in regions]))
        fitted_volume+=(hi-lo)*sum((1 if d%2==0 else -1)*fitted_area(segs)
                                     for segs,(d,_) in zip(pieces,before))
    origin=verts[faces[0][0]]
    terms=[]
    for a,b,c in faces:
        u,v,w=(minus(verts[i],origin) for i in (a,b,c))
        terms.append(sum(x*y for x,y in zip(u,cross3(v,w)))/6)
    from math import fsum
    mesh_volume=abs(fsum(terms))
    if section_volume<=0 or abs(mesh_volume-section_volume)>max(.0001,section_volume*1e-6):
        raise ValueError('切片体积与密闭网格不一致，未生成')
    if err+weld+zsnap>tol:
        raise ValueError('截面偏差估计超过设定容差，未生成')
    return {'layers':layers,'regions':region_layers,'error':err+weld+zsnap,'triangles':len(faces),'pieces':outcount,'raw_volume':mesh_volume,'fitted_volume':fitted_volume}
