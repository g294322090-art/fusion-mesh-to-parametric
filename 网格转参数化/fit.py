"""Piecewise circular fit of an ordered planar polyline (units independent)."""
import math
from dataclasses import dataclass

TAU=2*math.pi
EPS=1e-11

def sub(a,b): return (a[0]-b[0], a[1]-b[1])
def dot(a,b): return a[0]*b[0]+a[1]*b[1]
def cross(a,b): return a[0]*b[1]-a[1]*b[0]
def norm(a): return math.hypot(*a)
def dist(a,b): return norm(sub(a,b))

@dataclass(frozen=True)
class Piece:
    kind: str
    start: tuple
    end: tuple
    mid: tuple
    center: tuple
    sweep: float
    error: float

def line(ps):
    a,b=ps[0],ps[-1]
    u=sub(b,a)
    size=norm(u)
    if size<=EPS:return None
    u=(u[0]/size,u[1]/size)
    prev=0
    d=0
    for p in ps:
        v=sub(p,a)
        t=dot(v,u)
        if t<prev-EPS or t>size+EPS:return None
        prev=t
        d=max(d,abs(cross(v,u)))
    return Piece('line',a,b,None,None,0,d+EPS)

def arc(ps,m):
    a,b=ps[0],ps[-1]
    u,v=sub(m,a),sub(b,a)
    size=max(norm(u),norm(v))
    if size<=EPS:return None
    u=(u[0]/size,u[1]/size);v=(v[0]/size,v[1]/size)
    det=2*cross(u,v)
    if abs(det)<1e-9:return None
    uu,vv=dot(u,u),dot(v,v)
    c=(a[0]+size*(uu*v[1]-vv*u[1])/det,a[1]+size*(u[0]*vv-v[0]*uu)/det)
    va,vb,vm=sub(a,c),sub(b,c),sub(m,c)
    rad=norm(va)
    if rad<=EPS:return None
    sign=1 if det>0 else -1
    angle=lambda w: (sign*math.atan2(cross(va,w),dot(va,w)))%TAU
    sw=angle(vb)
    # Avoid full/major arcs and very flat ill-conditioned hits.
    if not 1e-5<sw<=math.pi+EPS or not 0<angle(vm)<sw:return None
    prev=va; end_ang=0.; err=0.
    for k,p in enumerate(ps[1:],1):
        w=sub(p,c)
        nr=norm(w)
        if nr<=EPS:return None
        delta=sign*math.atan2(cross(prev,w),dot(prev,w))
        if delta < -EPS or delta >= math.pi-EPS:return None
        end_ang+=delta
        if end_ang>sw+1e-8:return None
        d=sub(w,prev)
        u2=dot(d,d)
        t=max(0.,min(1.,-dot(prev,d)/u2)) if u2 else 0.
        rmin=norm((prev[0]+t*d[0],prev[1]+t*d[1]))
        # Radius extrema along each whole chord, not just at its vertices.
        if rmin<=EPS:return None
        err=max(err,abs(rmin-rad),abs(norm(prev)-rad),abs(nr-rad))
        prev=w
    if abs(end_ang-sw)>1e-8:return None
    return Piece('arc',a,b,m,c,sign*sw,err+EPS)

def choose(ps,budget,allow_lines=True):
    if len(ps)>=3:
        n=len(ps)-1
        picks=sorted({max(1,n//4),max(1,n//2),min(n-1,3*n//4)})
        arcs=[arc(ps,ps[i]) for i in picks]
        ok=[x for x in arcs if x is not None and x.error<=budget]
        if ok:return min(ok,key=lambda x:x.error)
    l=line(ps) if allow_lines else None
    return l if l is not None and l.error<=budget else None

def fit(points,budget,max_pieces=300,allow_lines=True):
    if not math.isfinite(budget) or budget<=0:raise ValueError('误差必须为正数')
    ps=[]
    for p in points:
        if len(p)!=2 or not all(math.isfinite(x) for x in p):raise ValueError('轮廓坐标无效')
        if not ps or ps[-1]!=p:ps.append(p)
    if len(ps)<2:raise ValueError('曲线采样点不足')
    if len(ps)>20000:raise ValueError('采样点太多；请分段选择曲线')
    if dist(ps[0],ps[-1])<=EPS:raise ValueError('仅支持开放样条；闭合轮廓请先在草图副本中分段')
    pending=[(0,len(ps)-1)]
    spans=[]
    while pending:
        i,j=pending.pop()
        v=choose(ps[i:j+1],budget,allow_lines)
        if v:spans.append((i,j,v))
        elif j-i>1:
            k=(i+j)//2
            pending.extend(((k,j),(i,k)))
        else:raise ValueError('此公差下不能全部拟合为圆弧，可允许直线兜底或适当放宽公差')
        if len(spans)+len(pending)>max_pieces:
            raise ValueError('需要超过 %d 段；请只选局部或放宽公差' % max_pieces)
    # Merge adjacent valid spans to reduce G-code blocks.
    compact=[]
    for i,j,v in spans:
        while compact:
            merged=choose(ps[compact[-1][0]:j+1],budget,allow_lines)
            if merged is None:break
            i=compact.pop()[0];v=merged
        compact.append((i,j,v))
    return [v for _,_,v in compact]

def max_join_angle(pieces):
    def tangent(p,at_end):
        if p.kind=='line':return sub(p.end,p.start)
        x,y=sub(p.end if at_end else p.start,p.center)
        return (-y,x) if p.sweep>0 else (y,-x)
    return max((math.degrees(abs(math.atan2(cross(tangent(a,True),tangent(b,False)),
                                            dot(tangent(a,True),tangent(b,False)))))
                for a,b in zip(pieces,pieces[1:])),default=0.)
