"""Conservative analytic reconstruction for an extruded plate with one blind engraving."""
from math import hypot
from .chain import area, fit_chain, flattened
from .closed import prepare_closed, face_normal
from .core import crossing_loops, fitted_area, nest, stabilize_ring, cross3, minus

AXES={'X':(1,2,0),'Y':(2,0,1),'Z':(0,1,2)}

def _distance(a,b,limit):
    # Lower bound for a directed Hausdorff metric: vertices to actual segments.
    # Both directions are evaluated; use tessellation well below the fit budget.
    bb=[(x,y,X-x,Y-y,(X-x)**2+(Y-y)**2,min(x,X)-limit,min(y,Y)-limit,max(x,X)+limit,max(y,Y)+limit)
        for (x,y),(X,Y) in zip(b,b[1:]) if (x,y)!=(X,Y)]
    worst=0.
    for px,py in a:
        best=limit*limit
        found=False
        for x,y,u,v,q,lx,ly,hx,hy in bb:
            if not lx<=px<=hx or not ly<=py<=hy:continue
            dx,dy=px-x,py-y
            t=max(0.,min(1.,(dx*u+dy*v)/q))
            dd=(dx-t*u)**2+(dy-t*v)**2
            if dd<=best:
                best=dd;found=True
        if not found:raise ValueError('实测截面偏差超出拟合预算')
        worst=max(worst,best)
    return worst**.5

def _plan(s,q,tol,key):
    axes=AXES[key]
    pts=[tuple(p[i] for i in axes) for p in q['points']]
    lo,hi=s['bounds'][axes[2]]
    span=hi-lo
    if span<tol*8:raise ValueError('板太薄，无法可靠分层')
    flats=[]
    for rs in q['faces']:
        xyz=[pts[i] for i in rs[0]]
        if max(p[2] for p in xyz)-min(p[2] for p in xyz)<=max(1.e-6,span*1e-6):
            angles=[cross3(minus(a,xyz[0]),minus(b,xyz[0]))[2] for a,b in zip(xyz[1:],xyz[2:])]
            if abs(sum(angles))>1.e-8:
                flats.append(sum(p[2] for p in xyz)/len(xyz))
        elif abs(face_normal(pts,rs[0])[2])>.014:
            raise ValueError('有斜壁或三维曲面，不能按直壁浅纹重建')
    lv=[]
    eps=max(1.e-6,span*3e-6)
    for h in sorted(flats):
        if not lv or h-lv[-1]>eps:lv.append(h)
    if len(lv)!=3 or abs(lo-lv[0])>eps or abs(hi-lv[-1])>eps:
        raise ValueError('没有识别出两侧板面及单一浅槽底面')
    middle=lv[1]
    # Original triangles provide undamaged internal sections. The sealed
    # cap is used above for height/topology, never as a substitute for contours.
    raw=[tuple(p[i] for i in axes) for p in s['points']]
    i=iter(s['indices']);faces=list(zip(i,i,i))
    def section(z):
        return sorted([stabilize_ring(r) for r in crossing_loops(raw,faces,z)],key=lambda r:-abs(area(r)))
    low=section((lo+middle)/2); high=section((middle+hi)/2)
    if sorted((len(low),len(high)))!=[1,2]:raise ValueError('非单层盲槽，拒绝填平')
    recessed=low if len(low)==2 else high
    solid=high if len(low)==2 else low
    recess_depth=(middle-lo) if len(low)==2 else (hi-middle)
    if not max(.002,tol*.5)<recess_depth<span*.45 or nest(recessed)!=((0,None),(1,0)):
        raise ValueError('凹纹不在单一浅槽条件内')
    budget=tol*.5
    arc_o,_=fit_chain(solid[0],True,budget,corner_deg=30,max_pieces=120)
    arc_i,_=fit_chain(recessed[1],True,budget,corner_deg=30,max_pieces=120)
    fo=flattened(arc_o,max(tol/120,1e-6));fi=flattened(arc_i,max(tol/120,1e-6))
    if nest([flattened(arc_o,tol/10),flattened(arc_i,tol/10)])!=((0,None),(1,0)):
        raise ValueError('凹纹拟合改变内外结构')
    worst=0.
    for a,b,n in ((lo,middle,len(low)),(middle,hi,len(high))):
        for frac in (.035,.25,.50,.75,.965):
            sk=section(a+(b-a)*frac)
            if len(sk)!=n:
                raise ValueError('不同深度的截面拓扑不一致')
            for actual,fit in zip(sk,(fo,fi)):
                worst=max(worst,_distance(actual,fit,tol*.9),_distance(fit,actual,tol*.9))
    regimes=[(lo,middle,[[arc_o,arc_i] if len(low)==2 else [arc_o]]),
             (middle,hi,[[arc_o,arc_i] if len(high)==2 else [arc_o]])]
    vd=fitted_area(arc_o)*span-fitted_area(arc_i)*recess_depth
    if abs(vd-q['volume'])>max(.0001,q['volume']*.002):
        raise ValueError('重建体积和实测体积不符')
    return dict(relief=True,axis=key,axis_ids=axes,regions=regimes,
                layers=[(a,b,r[0]) for a,b,r in regimes],pieces=len(arc_o)+len(arc_i),
                error=worst+tol/120,raw_volume=q['volume'],fitted_volume=vd,depth=recess_depth)

def plan_relief(s,tol,axis='自动'):
    q=prepare_closed(s)
    keys=[axis] if axis in AXES else sorted(AXES,key=lambda k:s['bounds'][AXES[k][2]][1]-s['bounds'][AXES[k][2]][0])
    errors=[]
    for k in keys:
        try:return _plan(s,q,tol,k)
        except ValueError as e:errors.append(k+': '+str(e))
    raise ValueError('；'.join(errors))
