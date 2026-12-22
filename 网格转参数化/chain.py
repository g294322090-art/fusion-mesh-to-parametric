"""Recover one unbranched sketch chain; preserve corners and closure."""
import math
from .fit import dist, fit, line as fit_line, norm, cross, dot, sub

def order(chains, join_eps, max_gap=None, report_repairs=False):
    if not chains or join_eps<=0:raise ValueError('请选择一条连续轮廓')
    nodes=[];adj=[];buckets={};edges=[];snapped=0.
    def node(p):
        nonlocal snapped
        cell=(math.floor(p[0]/join_eps),math.floor(p[1]/join_eps))
        candidates=[i for dx in (-1,0,1) for dy in (-1,0,1)
                    for i in buckets.get((cell[0]+dx,cell[1]+dy),())
                    if dist(nodes[i],p)<=join_eps]
        if len(candidates)>1:raise ValueError('端点有多个可能连接，请整理重叠线')
        if candidates:
            i=candidates[0];snapped=max(snapped,dist(nodes[i],p));return i
        i=len(nodes);nodes.append(p);adj.append([])
        buckets.setdefault(cell,[]).append(i)
        return i
    for chain in chains:
        if len(chain)<2:raise ValueError('选区有零长度元素')
        a,b=node(chain[0]),node(chain[-1]); k=len(edges)
        if a==b and (len(chains)>1 or max(dist(chain[0],p) for p in chain)<=join_eps):
            raise ValueError('请选择一个独立闭合轮廓，不要同时选闭合元素或过短线')
        edges.append((a,b,chain))
        adj[a].append(k);adj[b].append(k)
    if any(len(a)>2 for a in adj):raise ValueError('轮廓有分支或重复线，请只选一个简单轮廓')
    ends=[i for i,x in enumerate(adj) if len(x)==1]
    repairs=[]
    if max_gap is not None:
        if not math.isfinite(max_gap) or max_gap<=join_eps:
            raise ValueError('最大补缝距离太小或无效')
        if len(ends)>24:raise ValueError('断点超过 24 个，请分圈或先清理源图')
        match={}
        for i in ends:
            candidates=[j for j in ends if i!=j and dist(nodes[i],nodes[j])<=max_gap+1e-13]
            if len(candidates)>1:
                raise ValueError('一个断点可接多个端点，停止自动修补；请缩小补缝阈值或手工处理')
            if not candidates:
                p=nodes[i]
                raise ValueError('断点 (%.3f, %.3f) mm 在补缝上限内没有匹配；未修改原图' % (10*p[0],10*p[1]))
            match[i]=candidates[0]
        for i in ends:
            j=match[i]
            if match.get(j)!=i:raise ValueError('断点不能唯一双向配对；未修补')
            if i>j:continue
            a,b=nodes[i],nodes[j]
            k=len(edges)
            edges.append((i,j,[a,b]))
            adj[i].append(k);adj[j].append(k)
            repairs.append((a,b))
        ends=[]
    if len(ends) not in (0,2):raise ValueError('选区有断口或多条独立轮廓，请每次只选一条')
    closed=not ends
    start=ends[0] if ends else edges[0][0]
    curr=start
    used=set();out=[]
    while True:
        avail=[k for k in adj[curr] if k not in used]
        if not avail:break
        k=avail[0];used.add(k);a,b,pts=edges[k]
        if curr==b and a!=b:pts=list(reversed(pts));a,b=b,a
        seq=[nodes[a],*pts[1:-1],nodes[b]]
        out.extend(seq if not out else seq[1:])
        curr=b
    if len(used)!=len(edges):raise ValueError('选区不连通；每次只选一条轮廓')
    clean=[out[0]]
    for p in out[1:]:
        if dist(clean[-1],p)>1e-11:clean.append(p)
    if len(clean)<(4 if closed else 2):raise ValueError('轮廓太短或闭合轮廓退化')
    return (clean,closed,snapped,repairs) if report_repairs else (clean,closed,snapped)

def corner_angle(a,b,c):
    u,v=sub(b,a),sub(c,b)
    return math.degrees(abs(math.atan2(cross(u,v),dot(u,v))))

def simple_closed(ps):
    if len(ps)<4 or ps[0]!=ps[-1]:return False
    count=len(ps)-1
    tol=1e-10
    segs=sorted((min(a[0],b[0]),max(a[0],b[0]),min(a[1],b[1]),max(a[1],b[1]),i,a,b)
                for i,(a,b) in enumerate(zip(ps,ps[1:])))
    active=[];checks=0
    def side(a,b,c):
        u,v=sub(b,a),sub(c,a)
        s=cross(u,v);z=tol*max(norm(u),tol)
        return 1 if s>z else -1 if s<-z else 0
    for x0,x1,y0,y1,i,a,b in segs:
        active=[q for q in active if q[1]>=x0-tol]
        for _,_,yy0,yy1,j,c,d in active:
            checks+=1
            if checks>3_000_000:raise ValueError('轮廓太复杂，无法可靠检查闭合拓扑')
            if abs(i-j) in (1,count-1) or y0>yy1+tol or yy0>y1+tol:continue
            if side(a,b,c)*side(a,b,d)<=0 and side(c,d,a)*side(c,d,b)<=0:return False
        active.append((x0,x1,y0,y1,i,a,b))
    return True

def flattened(pieces,max_error):
    out=[pieces[0].start]
    for p in pieces:
        if p.kind=='arc':
            r=dist(p.start,p.center)
            step=min(math.pi/16,math.sqrt(8*max_error/r))
            n=max(2,math.ceil(abs(p.sweep)/step))
            if n+len(out)>30000:raise ValueError('拟合结果检查点太多，请分段')
            a=math.atan2(p.start[1]-p.center[1],p.start[0]-p.center[0])
            for i in range(1,n):
                phi=a+p.sweep*i/n
                out.append((p.center[0]+r*math.cos(phi),p.center[1]+r*math.sin(phi)))
        out.append(p.end)
    return out

def area(ps):
    ref=ps[0]
    return sum(cross(sub(a,ref),sub(b,ref)) for a,b in zip(ps,ps[1:]))/2

def fit_chain(ps,closed,budget,corner_deg=25.,allow_lines=True,max_pieces=300,bridges=()):
    if len(ps)>20000:raise ValueError('采样点太多；请分段选择')
    if not 5<=corner_deg<=175:raise ValueError('尖角阈值范围为 5–175 度')
    original=ps
    if closed:
        if not simple_closed(ps):raise ValueError('轮廓或拟补断口有自交、重叠或闭合问题；未生成')
        vertices=ps[:-1]
        hard=[i for i,p in enumerate(vertices)
              if corner_angle(vertices[i-1],p,vertices[(i+1)%len(vertices)])>=corner_deg]
        shift=hard[0] if hard else 0
        ps=vertices[shift:]+vertices[:shift]+[vertices[shift]]
    cuts=[0]+[i for i in range(1,len(ps)-1) if corner_angle(ps[i-1],ps[i],ps[i+1])>=corner_deg]+[len(ps)-1]
    corners=len(cuts)-2+(1 if closed and hard else 0)
    # Bridge anchors are inviolable; their connectors remain literal straight
    # segments even when the original-polyline interval is within fit budget.
    bridge_keys={frozenset(pair) for pair in bridges}
    if bridge_keys:
        if not closed: raise ValueError('补缝后轮廓未能闭合')
        actual={frozenset((a,b)) for a,b in zip(ps,ps[1:])}
        if not bridge_keys<=actual:raise ValueError('断口接点不一致，停止生成')
        anchors=set().union(*bridge_keys)
        cuts=sorted(set(cuts+[i for i,p in enumerate(ps) if p in anchors]))

    if allow_lines:
        # Keep long genuinely straight runs in imported segmented drawings.
        # Otherwise a greedy near-tangent merge can replace an exact straight
        # edge with an enormous-radius arc even though the error still passes.
        extra=[]
        i=1
        while i<len(ps)-1:
            if corner_angle(ps[i-1],ps[i],ps[i+1])>1e-6:
                i+=1
                continue
            j=i+1
            while j<len(ps)-1 and corner_angle(ps[j-1],ps[j],ps[j+1])<=1e-6:
                j+=1
            if j-i>=2 and dist(ps[i-1],ps[j])>budget*10:
                exact=fit_line(ps[i-1:j+1])
                if exact is not None and exact.error<budget/100:
                    extra.extend((i-1,j))
            i=j
        cuts=sorted(set(cuts+extra))
    if closed and len(cuts)==2:
        # A smooth ring must have at least two pieces; split at its most
        # distant sampled vertex from the first point to keep spans stable.
        cuts.insert(1,max(range(1,len(ps)-1),key=lambda i:dist(ps[0],ps[i])))
    result=[]
    for i,j in zip(cuts,cuts[1:]):
        left=max_pieces-len(result)
        if left<1:raise ValueError('超过输出段数限制，请分段处理')
        if j==i+1 and frozenset((ps[i],ps[j])) in bridge_keys:
            connector=fit_line(ps[i:j+1])
            if not connector:raise ValueError('补线无法生成')
            result.append(connector)
            continue
        exact=fit_line(ps[i:j+1]) if allow_lines else None
        if exact and exact.error<budget/100:
            result.append(exact)
        else:
            result.extend(fit(ps[i:j+1],budget,max_pieces=left,allow_lines=allow_lines))
    if closed:
        approx=flattened(result,budget/20)
        if not simple_closed(approx) or area(original)*area(approx)<=0:
            raise ValueError('拟合后闭合方向改变或出现相交，拒绝生成')
    return result,corners

