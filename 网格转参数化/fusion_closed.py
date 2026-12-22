"""Stable Fusion B-Rep APIs only; no preview mesh-conversion dependency."""
import adsk.core as C
import adsk.fusion as F
from .closed import face_normal, slab_boxes

def check(body, single=True):
    if not body or not body.isValid or not body.isSolid or body.volume<=1e-10 or (single and body.lumps.count!=1):
        raise RuntimeError('Fusion 没有生成单一闭合实体')
    return body

def make_closed(p):
    pts=p['points']; fs=p['faces']
    definition=F.BRepBodyDefinition.create()
    if not definition:raise RuntimeError('无法初始化 Fusion 实体内核')
    defs=definition.lumpDefinitions.add().shellDefinitions.add().faceDefinitions
    cp={}; verts={}; edges={}
    def point(i):
        if i not in cp:cp[i]=C.Point3D.create(*(x/10 for x in pts[i]))
        return cp[i]
    def vert(i):
        if i not in verts:
            verts[i]=definition.createVertexDefinition(point(i))
            if not verts[i]:raise RuntimeError('Fusion 拒绝修面顶点')
        return verts[i]
    for rs in fs:
        n=face_normal(pts,rs[0])
        plane=C.Plane.create(point(rs[0][0]),C.Vector3D.create(*n))
        f=defs.add(plane,False)
        if not f:raise RuntimeError('Fusion 拒绝重建平面面片')
        for r in rs:
            loop=f.loopDefinitions.add().bRepCoEdgeDefinitions
            for a,b in zip(r,r[1:]+r[:1]):
                i,j=min(a,b),max(a,b)
                if (i,j) not in edges:
                    edges[i,j]=definition.createEdgeDefinitionByCurve(vert(i),vert(j),C.Line3D.create(point(i),point(j)))
                e=edges[i,j]
                if not e or not loop.add(e,a>b):raise RuntimeError('Fusion 拒绝修面边界')
    out=definition.createBody()
    if not out:
        detail=getattr(definition,'outcomeInfo',None) or []
        raise RuntimeError('Fusion 无法缝合修面后的 BRep：'+str(detail)[:500])
    check(out)
    if abs(out.volume*1000-p['volume'])>max(.01,p['volume']*1e-5):
        raise RuntimeError('封闭 BRep 的体积与源壳体计算不符')
    return out

def store_closed(comp,body,name):
    feat=comp.features.baseFeatures.add()
    if not feat or not feat.startEdit():raise RuntimeError('无法建立独立实体特征')
    try:
        new=comp.bRepBodies.add(body,feat)
        if not new:raise RuntimeError('不能写入闭合实体')
        new.name=name
    finally:
        if not feat.finishEdit():raise RuntimeError('不能保存闭合实体特征')
    if comp.bRepBodies.count!=1:raise RuntimeError('保存后实体数异常')
    out=check(comp.bRepBodies.item(0))
    if abs(out.volume-body.volume)>max(1e-8,body.volume*1e-6):
        raise RuntimeError('Fusion 保存后实体体积变化')
    out.name=name
    feat.name='封闭面片实体（非参数化轮廓）'

def cut_brep(bodies,bounds,n,cuts,tol):
    masks=slab_boxes(bounds,n,cuts,tol)
    m=F.TemporaryBRepManager.get()
    source=check(m.copy(bodies[0]))
    for b in bodies[1:]:
        if not m.booleanOperation(source,b,F.BooleanTypes.UnionBooleanType):
            raise RuntimeError('Fusion 未能合并输入实体，不生成分件')
        check(source,False)
    check(source)
    result=[]; total=source.volume
    for xyz,u,v,x,y,z in masks:
        box=m.createBox(C.OrientedBoundingBox3D.create(C.Point3D.create(*(q/10 for q in xyz)),
              C.Vector3D.create(*u),C.Vector3D.create(*v),x/10,y/10,z/10))
        part=m.copy(source)
        if not box or not part or not m.booleanOperation(part,box,F.BooleanTypes.IntersectionBooleanType):
            raise RuntimeError('该切面没有切穿有效实料，或 Fusion 分割失败')
        check(part)
        if part.volume<=max(1e-9,total*1e-7):raise RuntimeError('切面产生薄碎片')
        result.append(part)
    if abs(sum(x.volume for x in result)-total)>max(1e-7,total*1e-5):
        raise RuntimeError('切前后总体积不符，不生成分件')
    return result,total
