"""Conservative axis-aligned cylinder with paired blind bores and repeated oblique U pockets."""
from collections import defaultdict,Counter
from statistics import median
from math import hypot, sqrt, sin,cos,pi, isfinite

def _one(sh, ax, tol):
    xyz=[(ax+i)%3 for i in range(3)]
    p=[tuple(v[k] for k in xyz) for v in sh['points']]
    a,b=min(v[0] for v in p),max(v[0] for v in p)
    caps=[[v for v in p if abs(v[0]-x)<1e-5] for x in (a,b)]
    if min(map(len,caps))<20:raise ValueError('未找到两端同形圆环')
    c=[tuple((min(v[k] for v in cap)+max(v[k] for v in cap))/2 for k in (1,2)) for cap in caps]
    if hypot(c[0][0]-c[1][0],c[0][1]-c[1][1])>tol*.15:raise ValueError('两端圆环不同轴')
    y0,z0=c[0]
    def r(v):return hypot(v[1]-y0,v[2]-z0)
    R=max(map(r,caps[0]));r0=min(map(r,caps[0]))
    if not R>tol*10 or not tol*5<r0<R*.8 or b-a<3*R:raise ValueError('轴比或同心孔不充分')
    for cap in caps:
        for radius in (r0,R):
            if sum(abs(r(v)-radius)<tol*.1 for v in cap)<12:raise ValueError('端环采样不足')
        if any(min(abs(r(v)-R),abs(r(v)-r0))>tol*.1 for v in cap):raise ValueError('端面不是两个同心圆环')
    bores=[v for v in p if abs(r(v)-r0)<tol*.1]
    m=(a+b)/2
    cuts=(max(v[0] for v in bores if v[0]<m),min(v[0] for v in bores if v[0]>m))
    if not a+tol<cuts[0]<cuts[1]<b-tol:raise ValueError('不能核实两端盲孔深度')
    planes=(a,cuts[0],cuts[1],b)
    if any(min(abs(v[0]-x) for x in planes)>tol*.1 for v in bores):raise ValueError('盲孔非平底')
    W=defaultdict(list)
    for x,y,z in p:
        if cuts[0]+tol<x<cuts[1]-tol:W[round(x,4)].append((y,z))
    pairs={x:((v[1][1]-v[0][1])/(v[1][0]-v[0][0])) for x,v in W.items() if len(v)==2 and abs(v[1][0]-v[0][0])>R}
    if len(pairs)<20:raise ValueError('缺相同轴站的跨面边界证据')
    slope=median(pairs.values())
    if not .015<abs(slope)<.7 or max(abs(k-slope) for k in pairs.values())>.001:raise ValueError('斜槽无一致倾斜轴')
    norm=hypot(1,slope)
    stations=[]
    for x in sorted(pairs):
        if not stations or x-stations[-1][-1]>R:stations.append([])
        stations[-1].append(x)
    side=sorted(x for x,v in W.items() if len(v)>=8)
    pockets=[]
    for row in stations:
        if len(row)<10:raise ValueError('槽轮廓站数太少')
        xL=max(x for x in side if x<row[0]); xR=min(x for x in side if x>row[-1])
        t=[median(z-slope*(y-y0) for y,z in W[x]) for x in row]
        floor=min(t); f=[x for x,v in zip(row,t) if abs(v-floor)<tol*.12]
        if len(f)<2 or f[-1]-f[0]<tol*2:raise ValueError('槽底直线不明确')
        l,rgt=f[0],f[-1]; al,ar=l-xL,xR-rgt
        heights=[]
        for x,v in zip(row,t):
            ratio=(l-x)/al if x<l else (x-rgt)/ar if x>rgt else 0
            if not 0<=ratio<=1:raise ValueError('边界超过槽肩')
            k=1-sqrt(1-ratio*ratio)
            if k>.08:heights.append((v-floor)/k)
        h=median(heights)
        if not min(al,ar,h)>tol*5 or max(abs(k-h) for k in heights)>tol*.30:raise ValueError('不能用标准椭圆过渡表示斜槽')
        pockets.append((xL,l,rgt,xR,floor,h))
    if not 1<=len(pockets)<=12:raise ValueError('斜槽数超出可核范围')
    for u,v in zip(pockets,pockets[1:]):
        if v[0]-u[3]<tol:raise ValueError('槽边界重叠')
    def section(x,slot):
        L,l,r,H,t,h=slot
        u=(l-x)/(l-L) if x<l else (x-r)/(H-r) if x>r else 0.
        return t+h*(1-sqrt(max(0,1-u*u)))
    def edist(x,t,slot):
        L,l,r,H,z,h=slot
        # distance to the two true ellipse quadrants in the cut plane
        def quarter(cx,sg,A):
            def f(theta):return (x-cx-sg*A*cos(theta))**2+((t-z-h+h*sin(theta))/norm)**2
            left,right=0.,pi/2
            for _ in range(35):
                u=(2*left+right)/3;v=(left+2*right)/3
                if f(u)<f(v):right=v
                else:left=u
            return sqrt(min(f(0),f(pi/2),f((left+right)/2)))
        return min(quarter(l,-1,l-L),quarter(r,1,H-r),hypot(x-min(max(x,l),r),(t-z)/norm))
    count=0; worst=0.
    def check(v):
        nonlocal count,worst
        x,y,z=v;rr=r(v);t=z-slope*(y-y0)
        S=next((sl for sl in pockets if sl[0]-tol<=x<=sl[3]+tol),None)
        d=[]
        if S is None or x<=S[0] or x>=S[3] or t<=section(x,S)+tol: d.append(abs(rr-R))
        if r0-tol<=rr<=R+tol:d.extend((abs(x-a),abs(x-b)))
        if rr<=r0+tol:d.extend((abs(x-cuts[0]),abs(x-cuts[1])))
        if x<=cuts[0]+tol or x>=cuts[1]-tol:d.append(abs(rr-r0))
        if S is not None and rr<=R+tol:
            d.append(edist(x,t,S))
            if t>=S[4]+S[5]-tol:d.extend((abs(x-S[0]),abs(x-S[3])))
        if not d or min(d)>tol:raise ValueError('斜槽原网格抽样与解析面超过容差')
        worst=max(worst,min(d));count+=1
    for v in p:check(v)
    f=sh['indices']
    org=p[0];volume=0.
    for i in range(0,len(f),3):
        vs=[p[k] for k in f[i:i+3]]
        check(tuple(sum(v[j] for v in vs)/3 for j in range(3)))
        for j in range(3):check(tuple((vs[j][k]+vs[(j+1)%3][k])/2 for k in range(3)))
        u,v,w=[tuple(v[k]-org[k] for k in range(3)) for v in vs]
        volume+=(u[0]*(v[1]*w[2]-v[2]*w[1])+u[1]*(v[2]*w[0]-v[0]*w[2])+u[2]*(v[0]*w[1]-v[1]*w[0]))/6
    return dict(kind='slotted_cylinder',axis_ids=tuple(xyz),span=(a,b),center=(y0,z0),radius=R,
                bore_radius=r0,blind=cuts,slope=slope,pockets=pockets,error=worst,count=count,
                raw_volume=abs(volume),source_bounds=sh['bounds'])

def detect(sh,tol):
    if len(sh['indices'])>24000:raise ValueError('过长的复杂曲面网格')
    errors=[]
    for axis in sorted(range(3),key=lambda k:sh['bounds'][k][0]-sh['bounds'][k][1]):
        try:return _one(sh,axis,tol)
        except (ValueError,ZeroDivisionError):continue
    raise ValueError('圆柱、同轴盲孔与斜槽无法通过解析几何/网格的一致性核验')

