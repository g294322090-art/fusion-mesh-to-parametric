"""Fusion 360 add-in. No modifying source mesh or running CAM."""
import traceback
import adsk.core as C
import adsk.fusion as F
from .analytic import analyze
from .stl_input import read_stl, UNITS
from pathlib import Path

ID='XM_MeshParametric_063_CN'
PANEL='SolidScriptsAddinsPanel'
handlers=[]

def build_solid(comp,plan,tol):
    if plan.get('kind')=='slotted_cylinder':return build_cylinder(comp,plan,tol)
    extrudes=comp.features.extrudeFeatures
    order=plan['axis_ids']
    axis=order[2]
    direction=('x','y','z')[axis]
    base=(comp.yZConstructionPlane,comp.xZConstructionPlane,comp.xYConstructionPlane)[axis]
    normal=getattr(base.geometry.normal,direction)
    prior=comp.bRepBodies.count
    solid=None
    for k,(lo,hi,regions) in enumerate(plan['regions']):
        plane=base
        if abs(lo)>1e-8:
            pin=comp.constructionPlanes.createInput()
            if not pin.setByOffset(plane,C.ValueInput.createByString('%.9f mm'%(lo*normal))):
                raise RuntimeError('无法设置截面高度')
            plane=comp.constructionPlanes.add(pin)
            if not plane:raise RuntimeError('无法建立截面平面')
            plane.name='第 %d 层高度'%(k+1)
        for jregion,rings in enumerate(regions):
            sketch=comp.sketches.add(plane)
            if not sketch:raise RuntimeError('无法建立截面草图')
            sketch.name='第 %d 层 · 区域 %d 轮廓'%(k+1,jregion+1)
            def coord(xy):
                v=sketch.modelToSketchSpace(C.Point3D.create(*([xy[0]/10,xy[1]/10,lo/10][order.index(k)] for k in range(3))))
                if abs(v.z)>1e-5:
                    raise RuntimeError('草图平面偏移与截面不符')
                return C.Point3D.create(v.x,v.y,0)
            sketch.isComputeDeferred=True
            try:
                for ring in rings:
                    if len(ring)==1 and ring[0].kind=='circle':
                        p=ring[0]
                        from math import dist
                        if not sketch.sketchCurves.sketchCircles.addByCenterRadius(coord(p.center),dist(p.center,p.start)/10):
                            raise RuntimeError('无法生成解析圆')
                        continue
                    first=joint=None
                    for j,p in enumerate(ring):
                        a,b=coord(p.start),coord(p.end)
                        start=joint if joint is not None else a
                        end=first if j==len(ring)-1 else b
                        if p.kind=='arc':
                            curve=sketch.sketchCurves.sketchArcs.addByThreePoints(start,coord(p.mid),end)
                        else:
                            curve=sketch.sketchCurves.sketchLines.addByTwoPoints(start,end)
                        if not curve:raise RuntimeError('Fusion 无法生成截面线段')
                        pts=[curve.startSketchPoint,curve.endSketchPoint]
                        s=min(pts,key=lambda e:e.geometry.distanceTo(a))
                        joint=min(pts,key=lambda e:e.geometry.distanceTo(b))
                        if first is None:first=s
                        if s==joint or max(s.geometry.distanceTo(a),joint.geometry.distanceTo(b))>max(1e-7,tol/1000):
                            raise RuntimeError('Fusion 改变了截面端点')
            finally:
                sketch.isComputeDeferred=False
            choices=[sketch.profiles.item(i) for i in range(sketch.profiles.count)
                     if sketch.profiles.item(i).profileLoops.count==len(rings)]
            if len(choices)!=1:
                raise RuntimeError('无法唯一定位带孔实料区域，拒绝猜测')
            op=F.FeatureOperations.NewBodyFeatureOperation if k==0 and jregion==0 else F.FeatureOperations.JoinFeatureOperation
            a=extrudes.createInput(choices[0],op)
            extent=F.DistanceExtentDefinition.create(C.ValueInput.createByString('%.9f mm'%(hi-lo)))
            if not a.setOneSideExtent(extent,F.ExtentDirections.PositiveExtentDirection if normal>0 else F.ExtentDirections.NegativeExtentDirection):
                raise RuntimeError('不能设置拉伸距离')
            feature=extrudes.add(a)
            if not feature or comp.bRepBodies.count!=prior+1 or feature.bodies.count!=1 or not feature.bodies.item(0).isSolid:
                raise RuntimeError('截面没有合为单一实体')
            solid=feature.bodies.item(0)
            feature.name='第 %d 层 · 区域 %d 拉伸'%(k+1,jregion+1)
            sketch.isVisible=False
    actual=solid.volume*1000
    if abs(actual-plan['fitted_volume'])>max(.02,plan['fitted_volume']*.002):
        raise RuntimeError('生成实体体积与拟合截面不符，可能填错了孔或缺失区域')
    bounds=solid.boundingBox
    height=(getattr(bounds.maxPoint,direction)-getattr(bounds.minPoint,direction))*10
    if abs(height-(plan['layers'][-1][1]-plan['layers'][0][0]))>max(.002,tol/20):
        raise RuntimeError('生成高度与原截面层高不一致')

    if 'source_bounds' in plan:
        limits=plan['source_bounds']
        bound_delta=max(abs(getattr(p,k)*10-limits[i][side])
                        for side,p in enumerate((bounds.minPoint,bounds.maxPoint))
                        for i,k in enumerate('xyz'))
        if bound_delta>tol+1e-6:
            raise RuntimeError('生成实体外包尺寸或位置超出拟合容差')
    return solid

from math import pi
def build_cylinder(c,p,tol):
    axes=p['axis_ids'];ax,ay,az=axes
    prior=c.bRepBodies.count
    xa,xb=p['span'];y,z=p['center']; yref=y-2*p['radius'];s=p['slope']
    planes=(c.yZConstructionPlane,c.xZConstructionPlane,c.xYConstructionPlane)
    Fp=F.FeatureOperations
    def w(x,y,z):
        v=(x,y,z);return C.Point3D.create(*(v[axes.index(k)]/10 for k in range(3)))
    def v(mm):return C.ValueInput.createByString('%.10f mm'%mm)
    def plane(k,off):
        base=planes[k];sg=getattr(base.geometry.normal,'xyz'[k])
        i=c.constructionPlanes.createInput()
        if not i.setByOffset(base,v(off*sg)):raise RuntimeError('轴向参考平面未建立')
        result=c.constructionPlanes.add(i);result.isLightBulbOn=False
        return result
    def ext(sk,pr,length,sg,op,name):
        fs=c.features.extrudeFeatures;i=fs.createInput(pr,op)
        if not i.setOneSideExtent(F.DistanceExtentDefinition.create(v(length)),
             F.ExtentDirections.PositiveExtentDirection if sg>0 else F.ExtentDirections.NegativeExtentDirection):
            raise RuntimeError('圆柱或槽的拉伸定义失败')
        if op==Fp.CutFeatureOperation:i.participantBodies=[solid]
        f=fs.add(i)
        if not f or f.bodies.count!=1 or c.bRepBodies.count!=prior+1:raise RuntimeError('轴向操作生成了错误数量的实体')
        f.name=name;sk.isVisible=False
        return f.bodies.item(0)
    def circ(x,r,length,sg,cut,name):
        cp=plane(ax,x);sk=c.sketches.add(cp);sk.name=name+' · 圆草图'
        sk.sketchCurves.sketchCircles.addByCenterRadius(sk.modelToSketchSpace(w(x,y,z)),r/10)
        return ext(sk,sk.profiles.item(0),length,sg*getattr(cp.geometry.normal,'xyz'[ax]),Fp.CutFeatureOperation if cut else Fp.NewBodyFeatureOperation,name)
    solid=circ(xa,p['radius'],xb-xa,1,False,'解析圆柱')
    solid=circ(xa,p['bore_radius'],p['blind'][0]-xa,1,True,'轴端盲孔 A')
    solid=circ(xb,p['bore_radius'],xb-p['blind'][1],-1,True,'轴端盲孔 B')
    off=p['radius']*.1
    anchors=[]
    for j,(yy,zz) in enumerate(((yref,z),(yref+off,z-off/s))):
        sk=c.sketches.add(plane(ay,yy));sk.name='斜槽切削轴参考 %d'%(j+1)
        for x in ((xa,xb) if j==0 else (xa,)):
            q=sk.sketchPoints.add(sk.modelToSketchSpace(w(x,yy,zz)));q.isFixed=True;anchors.append(q)
        sk.isVisible=False
    ip=c.constructionPlanes.createInput()
    if not ip.setByThreePoints(*anchors):raise RuntimeError('无法构造斜槽切削面')
    cp=c.constructionPlanes.add(ip);cp.isLightBulbOn=False;cp.name='斜槽切削截面'
    n=cp.geometry.normal;o=cp.geometry.origin
    ny=getattr(n,'xyz'[ay]);nz=getattr(n,'xyz'[az])
    if abs(nz/ny-s)>1e-6:raise RuntimeError('斜槽切削方向不合证据')
    sk=c.sketches.add(cp);sk.name='原生椭圆弧斜槽轮廓';sk.isComputeDeferred=True
    def at(x,t):
        q=w(x,y,t);gd=(q.x-o.x)*n.x+(q.y-o.y)*n.y+(q.z-o.z)*n.z
        return sk.modelToSketchSpace(C.Point3D.create(q.x-gd*n.x,q.y-gd*n.y,q.z-gd*n.z))
    try:
        for L,l,r,R,t,h in p['pockets']:
            top=z+2*p['radius'];ceil=t+h
            for cx,rx,a in ((l,l-L,pi),(r,R-r,3*pi/2)):
                q=at(cx,ceil);maj=q.vectorTo(at(cx+rx,ceil));mi=q.vectorTo(at(cx,ceil+h))
                rev=maj.crossProduct(mi).z<0
                if rev:mi.scaleBy(-1)
                if not sk.sketchCurves.sketchEllipticalArcs.addByAngle(q,maj,mi,(-a-pi/2 if rev else a),pi/2):
                    raise RuntimeError('原生椭圆弧未生成')
            for a1,b1 in [((L,ceil),(L,top)),((L,top),(R,top)),((R,top),(R,ceil)),((l,t),(r,t))]:
                if not sk.sketchCurves.sketchLines.addByTwoPoints(at(*a1),at(*b1)):raise RuntimeError('斜槽轮廓不闭合')
    finally:sk.isComputeDeferred=False
    if sk.profiles.count!=len(p['pockets']):raise RuntimeError('斜槽闭合轮廓数量不符')
    profiles=C.ObjectCollection.create()
    for q in sk.profiles:profiles.add(q)
    solid=ext(sk,profiles,5*p['radius'],ny,Fp.CutFeatureOperation,'解析斜槽切除')
    if not solid.isSolid or abs(solid.volume*1000/p['raw_volume']-1)>.01:raise RuntimeError('圆柱BRep闭合或体积未通过')
    box=solid.boundingBox
    delta=max(abs(getattr(q,k)*10-p['source_bounds'][i][side]) for side,q in enumerate((box.minPoint,box.maxPoint)) for i,k in enumerate('xyz'))
    if delta>tol+1e-6:raise RuntimeError('圆柱BRep位置/尺寸超容差')
    return solid

def _file_dialog(ui):
    dlg=ui.createFileDialog()
    dlg.title='选择原始 STL（按指定单位导入）'
    dlg.filter='STL 文件 (*.stl)'
    dlg.isMultiSelectEnabled=False
    return dlg

def execute(inputs, ui=None):
    app=C.Application.get()
    if ui is None:ui=app.userInterface
    doc=app.activeDocument
    d=F.Design.cast(app.activeProduct)
    if not d or d.designType!=F.DesignTypes.ParametricDesignType:
        raise ValueError('请在启用设计历史的文档中运行。')
    root=d.rootComponent
    filemode=inputs.itemById('source').selectedItem.name=='直接读取原始 STL'
    reference=None
    if filemode:
        dlg=_file_dialog(ui)
        if dlg.showOpen()!=C.DialogResults.DialogOK:return
        unit=inputs.itemById('unit').selectedItem.name
        pts,indices=read_stl(dlg.filename,unit)
        source_line='来源：原始 STL「%s」，按所选 %s 换算一次；STL 不自带单位。'%(Path(dlg.filename).name,unit)
    else:
        selection=inputs.itemById('mesh')
        if selection.selectionCount!=1:raise ValueError('请选择一个网格实体。')
        body=F.MeshBody.cast(selection.selection(0).entity)
        if not body or body.assemblyContext or body.parentComponent!=root:
            raise ValueError('请选择根组件网格，装配局部坐标不在本版支持范围。')
        mesh=body.displayMesh
        if not mesh or mesh.triangleCount>40000:raise ValueError('无法读取网格或超过四万面。')
        pts=[(p.x*10,p.y*10,p.z*10) for p in mesh.nodeCoordinates]
        indices=list(mesh.nodeIndices)
        raw=inputs.itemById('reference').value.strip()
        reference=float(raw) if raw else None
        if reference is not None and not reference>0:raise ValueError('请输入正数毫米，留空表示保留导入尺寸。')
        source_line='来源：现有 Fusion 网格「%s」；使用其当前模型坐标。'%body.name
    custom=inputs.itemById('advanced').value.strip()
    dims,scale,tol,jobs=analyze(pts,indices,reference,float(custom) if custom else None)
    ok=[(i,p) for i,p,e in jobs if p]
    lines=[source_line,'当前外包尺寸 (mm)：%s'%(' × '.join('%.3f'%x for x in dims)),
           '输出外包参考 (mm)：%s；比例 %.8g，原点不移动。'%(' × '.join('%.3f'%(x*scale) for x in dims),scale),
           ('按原STL数值与选定单位重建，不额外缩放。' if filemode else ('未提供可信实物基准：保持导入尺寸，比例未核实。' if reference is None else '比例按填写的实物基准计算。'))+' 拟合限值 %.4f mm。'%tol,
           '识别 %d/%d 件；未识别的只保留原网格。'%(len(ok),len(jobs))]
    lines.extend('壳 %02d：%s'%(i,(('%s %.4f mm；%s%s'%('网格到解析面的抽样偏差' if p.get('kind') else '估算截面偏差',p['error'],'超过0.05 mm必须人工核尺' if p['error']>.05 else '加工前核尺','；已验证共线 T 接缝' if p.get('repaired') else ''))) if p else '未识别：'+e) for i,p,e in jobs)
    if any(e and e.startswith('曲线保真拦截：') for i,p,e in jobs):
        lines.extend(['本次停止整组生成。细密短线不能用作疑似圆孔或圆角的替代。','先核对单位和至少一条可信实物尺寸。只有确认当前尺寸本身正确时，才由你手动决定能否使用更宽容差。'])
        ui.messageBox('\n'.join(lines),'网格转参数化 · 曲线保真拦截')
        return
    if not ok:ui.messageBox('\n'.join(lines),'网格转参数化'); return
    if ui.messageBox('\n'.join(lines)+'\n\n核对尺寸并生成？','网格转参数化',C.MessageBoxButtonTypes.YesNoButtonType)!=C.DialogResults.DialogYes:return
    if app.activeDocument!=doc:raise ValueError('活动文档已变化，本次不生成。')
    grouped=inputs.itemById('split').value
    group=root.occurrences.addNewComponent(C.Matrix3D.create())
    try:
        group.component.name='网格参数化 · 重建结果'
        if filemode:
            imported=group.component.meshBodies.addByTriangleMeshData([w/10 for v in pts for w in v],indices,[],[])
            if not imported or not imported.displayMesh or imported.displayMesh.triangleCount!=len(indices)//3:
                raise RuntimeError('原文件基准网格写入失败；未保留部分结果。')
            actual=imported.displayMesh.nodeCoordinates
            delta=max(abs(fn(getattr(v,k)*10 for v in actual)-fn(p[i] for p in pts)) for fn in (min,max) for i,k in enumerate('xyz'))
            if delta>max(.0001,max(dims)*1e-6):raise RuntimeError('原文件基准网格尺寸或原点未核实；已停止。')
            imported.name='原始 STL 参考 · '+unit
            imported.isLightBulbOn=False
        for i,p in ok:
            comp=group.component
            if grouped:
                comp=comp.occurrences.addNewComponent(C.Matrix3D.create()).component
                comp.name='原有部件 %02d'%i
            solid=build_solid(comp,p,tol)
            solid.name='可编辑实体 %02d'%i
    except Exception as exc:
        if not group.deleteMe():raise RuntimeError('输出清理未完成，请撤销本次命令。') from exc
        raise
    ui.messageBox(('已生成 %d 件。'%len(ok))+('按所选单位保留参考网格（默认隐藏，供比对）。' if filemode else '原网格未改动。')+'未保存、未导出。','网格转参数化')

class Exec(C.CommandEventHandler):
    def notify(self,args):
        ui=C.Application.get().userInterface
        try:execute(args.command.commandInputs)
        except ValueError as e:ui.messageBox(str(e),'STL 拆件与重建 · 未生成')
        except Exception:ui.messageBox(traceback.format_exc(limit=6),'STL 拆件与重建 · 未通过')

def _mode_inputs(inputs):
    is_file=inputs.itemById('source').selectedItem.name=='直接读取原始 STL'
    inputs.itemById('unit').isVisible=is_file
    inputs.itemById('mesh').isVisible=not is_file
    inputs.itemById('reference').isVisible=not is_file

class Changed(C.InputChangedEventHandler):
    def notify(self,args):
        if args.input.id=='source':_mode_inputs(args.inputs)

class Created(C.CommandCreatedEventHandler):
    def notify(self,args):
        cmd=args.command
        inputs=cmd.commandInputs
        source=inputs.addDropDownCommandInput('source','网格来源',C.DropDownStyles.TextListDropDownStyle)
        source.listItems.add('直接读取原始 STL',True)
        source.listItems.add('选择现有 Fusion 网格',False)
        unit=inputs.addDropDownCommandInput('unit','STL单位',C.DropDownStyles.TextListDropDownStyle)
        for name in UNITS:unit.listItems.add(name,name=='毫米 (mm)')
        s=inputs.addSelectionInput('mesh','现有网格','选择根组件中的一个网格实体')
        s.addSelectionFilter('MeshBodies')
        s.setSelectionLimits(0,1)
        inputs.addBoolValueInput('split','按原有独立件组织输出',True,'',False)
        inputs.addStringValueInput('reference','实物最长边(mm)，留空沿用导入尺寸','')
        inputs.addStringValueInput('advanced','高级拟合容差(mm)，留空自动','')
        _mode_inputs(inputs)
        ch=Changed()
        cmd.inputChanged.add(ch)
        handlers.append(ch)
        evt=Exec()
        cmd.execute.add(evt)
        handlers.append(evt)

def run(context):
    ui=C.Application.get().userInterface
    d=ui.commandDefinitions.itemById(ID) or ui.commandDefinitions.addButtonDefinition(
        ID,'网格转参数化 0.6.3 测试版','原生草图与拉伸重建；先核对尺寸，不修改原网格。','')
    h=Created()
    d.commandCreated.add(h);handlers.append(h)
    panel=ui.allToolbarPanels.itemById(PANEL)
    if panel and not panel.controls.itemById(ID):
        panel.controls.addCommand(d).isPromoted=True

def stop(context):
    ui=C.Application.get().userInterface
    panel=ui.allToolbarPanels.itemById(PANEL)
    c=panel.controls.itemById(ID) if panel else None
    if c:c.deleteMe()
    d=ui.commandDefinitions.itemById(ID)
    if d:d.deleteMe()
    handlers.clear()
