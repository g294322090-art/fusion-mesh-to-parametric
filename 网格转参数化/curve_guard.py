"""Detect fine, persistent curvature without authorizing polygon replacement."""
from math import atan2, hypot, pi
from .fit import arc

def _circle_three(a,b,c):
    u=(b[0]-a[0],b[1]-a[1]); v=(c[0]-a[0],c[1]-a[1])
    d=2*(u[0]*v[1]-u[1]*v[0])
    if abs(d)<1e-10:return None
    u2=u[0]**2+u[1]**2;v2=v[0]**2+v[1]**2
    return (a[0]+(u2*v[1]-v2*u[1])/d,a[1]+(u[0]*v2-v[0]*u2)/d)

def _ring_hint(p):
    # Use shape evidence only, not physical dimensions or the number of edges alone.
    n=len(p)
    if n<20:return None
    c=_circle_three(p[0],p[n//3],p[2*n//3])
    if c is None:return None
    v=[(x-c[0],y-c[1]) for x,y in p]
    r=hypot(*v[0])
    if r<=0:return None
    dev=max(abs(hypot(*z)-r) for z in v)
    if dev>r*.0005:return None
    angles=[atan2(x[0]*y[1]-x[1]*y[0],x[0]*y[0]+x[1]*y[1]) for x,y in zip(v,v[1:]+v[:1])]
    sweep=sum(angles)
    if abs(abs(sweep)-2*pi)>.01 or not all(.015<abs(x)<.34 and x*sweep>0 for x in angles):return None
    # Exact minimum radius along each edge, versus the supported analytic ring.
    chord=0.
    for x,y in zip(v,v[1:]+v[:1]):
        d=(y[0]-x[0],y[1]-x[1]); n2=d[0]**2+d[1]**2
        t=min(1.,max(0.,-(x[0]*d[0]+x[1]*d[1])/n2))
        chord=max(chord,abs(r-hypot(x[0]+t*d[0],x[1]+t*d[1])))
    return max(dev,chord)

def _segment_hint(run,tol):
    for i in range(len(run)-5):
        # Six consecutive line segments, all turning by small but measurable angles.
        p=[v.start for v in run[i:i+6]]+[run[i+5].end]
        d=[(b[0]-a[0],b[1]-a[1]) for a,b in zip(p,p[1:])]
        ang=[atan2(a[0]*b[1]-a[1]*b[0],a[0]*b[0]+a[1]*b[1]) for a,b in zip(d,d[1:])]
        if not all(.023<abs(a)<.31 and a*ang[0]>0 for a in ang):continue
        if max(map(abs,ang))>1.8*min(map(abs,ang)):continue
        f=arc(p,p[3])
        if not f:continue
        r=hypot(f.start[0]-f.center[0],f.start[1]-f.center[1])
        if r<=0 or max(abs(hypot(x-f.center[0],y-f.center[1])-r) for x,y in p)>r*.00035:continue
        if f.error>tol*1.5:return f.error
    return None

def guard(regions,tol):
    for _,_,groups in regions:
        for group in groups:
            for ring in group:
                if all(v.kind=='line' for v in ring):
                    e=_ring_hint([v.start for v in ring])
                    if e is not None and e>tol:return ('疑似圆形闭环（可能是圆孔或高边数多边形）',e)
                    ew=_segment_hint((ring+ring)[:len(ring)+5],tol)
                    if ew is not None:return ('有稳定曲率的疑似圆弧边界',ew)
                else:
                    # Don't treat legitimate straight segments alongside native curves as
                    # a run across the analytic feature boundary.
                    shift=next(i for i,v in enumerate(ring) if v.kind!='line')
                    streak=[]
                    for v in ring[shift:]+ring[:shift+1]:
                        if v.kind=='line':streak.append(v);continue
                        e=_segment_hint(streak,tol)
                        if e is not None:return ('有稳定曲率的疑似圆弧边界',e)
                        streak=[]
    return None

