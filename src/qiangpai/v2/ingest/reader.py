"""DXF adapter: explicit selections only; no layer-name inference."""
import importlib.util
import math
import re
from pathlib import Path
import ezdxf
from ezdxf import recover
from ezdxf.path import make_path
from ezdxf.tools.text import plain_mtext
from shapely.geometry import Polygon, Point, LineString
from shapely.affinity import scale as scale_geom
from shapely.ops import polygonize, unary_union
from qiangpai.v2.io import dump, collection, feature
from qiangpai.v2.health.overlay import covers_tol
from .registration import IngestError, match_rings, similarity, apply, survey_labels, control_registration, anchor_labels
from .heights import resolve
from .dedupe import classify


def decode(text):
    def gbk(m):
        try:return bytes.fromhex(m[1]).decode('gbk')
        except (ValueError,UnicodeDecodeError):return '�'
    return plain_mtext(re.sub(r'\\M\+5([0-9A-Fa-f]{4})',gbk,text)).replace('\\P','\n')


def inventory_module(path):
    spec=importlib.util.spec_from_file_location('p1_inventory_geometry',path)
    module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    return module


def selected(e, selectors, inherited=None):
    layer=inherited if e.dxf.get('layer','0')=='0' and inherited else e.dxf.get('layer','0')
    return any((s.get('layer_or_handle') if isinstance(s,dict) else s) in (layer,e.dxf.get('handle')) for s in selectors)


_INSUNITS_MM_SCALE_WARN='文件头 INSUNITS=毫米，但图面尺度按米使用'


def _insunits_mm_looks_like_metres(redline_area):
    """Scale sanity check for $INSUNITS=4 (mm): a real urban parcel drawn in metres
    has characteristic side 10..2000 m (100 m²..4 km²), which shrinks to <=4 m²
    (side <=2 m) under mm scaling, whereas a genuine mm parcel is orders of magnitude larger."""
    if redline_area is None or not math.isfinite(redline_area) or redline_area<=0:
        return False
    side_m=redline_area**.5
    area_mm=redline_area*1e-6
    return area_mm<=4. and 10.<=side_m<=2000.


def units(declared, insunits, redline_area=None, expected_area=None):
    inferred={6:'m',4:'mm'}.get(insunits)
    area_unit=None
    if expected_area and redline_area:
        for unit,factor in (('mm',.001),('m',1.)):
            if abs(redline_area*factor**2/expected_area-1)<=.01:area_unit=unit
    warnings=[]
    if declared!='auto':
        answer=declared
        method='user'
        if any(u and u!=declared for u in (inferred,area_unit)):
            warnings.append('显式单位与INSUNITS/面积反推不一致')
    elif inferred=='m':
        answer='m'
        method='INSUNITS'
    elif inferred=='mm':
        if area_unit=='m':
            answer='m'
            method='area'
            warnings.append(_INSUNITS_MM_SCALE_WARN)
        elif area_unit is None and _insunits_mm_looks_like_metres(redline_area):
            answer='m'
            method='scale'
            warnings.append(_INSUNITS_MM_SCALE_WARN)
        else:
            answer='mm'
            method='INSUNITS'
    else:
        answer=area_unit
        method='area'
    if answer not in ('m','mm'):raise IngestError('UNITS_UNKNOWN','INSUNITS与指标面积均无法判定')
    return dict(unit=answer,factor=.001 if answer=='mm' else 1.,method=method,INSUNITS=insunits,warnings=warnings)


def scan_proxies(doc, mapping):
    rows=[];seen=set()
    for block in doc.blocks:
        for e in block:
            if e.dxftype() in ('ACAD_PROXY_ENTITY','ACAD_PROXY_OBJECT'):
                key=e.dxf.get('handle')
                if key in seen:continue
                seen.add(key)
                marked=any(selected(e,selectors) for selectors in mapping.values())
                rows.append(dict(handle=key,layer=e.dxf.get('layer'),block=block.name,level='ERROR' if marked else 'WARN'))
    for e in doc.objects:
        if e.dxftype()=='ACAD_PROXY_OBJECT':
            if e.dxf.get('handle') in seen:continue
            rows.append(dict(handle=e.dxf.get('handle'),layer=e.dxf.all_existing_dxf_attribs().get('layer'),block='OBJECTS',level='WARN'))
    by_handle={row['handle']:row for row in rows}
    def walk(entity, inherited=False, stack=()):
        marked=inherited or any(selected(entity,selectors) for selectors in mapping.values())
        if entity.dxftype()=='INSERT':
            name=entity.dxf.name
            if name in stack:return
            for child in doc.blocks.get(name):walk(child,marked,(*stack,name))
        elif entity.dxftype() in ('ACAD_PROXY_ENTITY','ACAD_PROXY_OBJECT') and marked:
            row=by_handle.get(entity.dxf.get('handle'))
            if row:row['level']='ERROR';row['selection_basis']='指认块/图层递归继承'
    for entity in doc.modelspace():walk(entity)
    return rows


def read_one(file, request, site, inv):
    path=Path(file['path']); mapping=request['layer_map'].get(path.name,{})
    fixes=0;method='readfile'
    try:doc=ezdxf.readfile(path)
    except Exception:
        doc,audit=recover.readfile(path);fixes=len(audit.fixes);method='recover.readfile'
    proxies=scan_proxies(doc,mapping)
    report=dict(file=path.name,read_method=method,repair_count=fixes,proxies=proxies,warnings=[],errors=[],blocks=[],texts=[],open_houses=[])
    if any(p['level']=='ERROR' for p in proxies):
        raise IngestError('PROXY_SELECTED','指认层含代理实体；用天正分解/导出T3。'+str(proxies))
    if proxies:report['warnings'].append('非指认图层代理实体，未作为输入：'+str(len(proxies)))
    raw=[];texts=[];anchors=[]
    def expand(e,parent=None,layer=None,roles=(),depth=0):
        effective=layer if e.dxf.get('layer','0')=='0' and layer else e.dxf.get('layer','0')
        roles=tuple(sorted(set(roles)|{role for role,selectors in mapping.items() if selected(e,selectors,layer)}))
        if e.dxftype()=='INSERT':
            if depth>32:raise IngestError('BLOCK_DEPTH','递归块深度超限')
            if roles:report['blocks'].append(dict(handle=e.dxf.get('handle'),name=e.dxf.name,parent=parent))
            for v in e.virtual_entities():expand(v,parent or e.dxf.get('handle'),effective,roles,depth+1)
            return
        if e.dxftype()=='POINT':
            xy=list(e.dxf.location)[:2]
            anchors.append(dict(kind='POINT',handle=e.dxf.get('handle'),drawing_xy=xy,attachment_xy=xy))
        elif e.dxftype()=='LEADER' and len(e.vertices)>=2:
            anchors.append(dict(kind='LEADER',handle=e.dxf.get('handle'),drawing_xy=list(e.vertices[0])[:2],attachment_xy=list(e.vertices[-1])[:2]))
        if e.dxftype() in ('TEXT','MTEXT','ATTRIB'):
            text=inv.text_record(e);text['raw_text']=e.text if e.dxftype()=='MTEXT' else e.dxf.get('text','');text['text']=decode(text['raw_text']);text['layer']=effective
            origin=e.origin_of_copy
            text['handle']=e.dxf.get('handle') or (origin.dxf.get('handle') if origin is not None else None)
            text['parent_insert']=parent
            texts.append(text)
            if '�' in text['text']:report['warnings'].append('文字乱码 '+str(text['handle']))
        if not roles and mapping.get('neighbor_bldg') and e.dxftype() in ('LWPOLYLINE','POLYLINE') and e.is_closed:
            roles=('partition_candidate',)
        if roles:
            try:g=inv.geometry(e,1.)
            except Exception as exc:raise IngestError('GEOMETRY',str(exc)) from exc
            if g:
                g.update(src_file=path.name,src_handle=e.dxf.get('handle') or (e.origin_of_copy.dxf.get('handle') if e.origin_of_copy is not None else f'{parent}/virtual/{len(raw)}'),src_layer=effective,from_block=bool(parent),parent_insert=parent,roles=roles)
                raw.append(g)
    for e in doc.modelspace():expand(e)
    red=[g for g in raw if 'redline' in g['roles']]
    primary_handle=site.get('primary_handle') if isinstance(site,dict) else None
    def _red_area(g):
        area=g.get('area_m2')
        if not area and g.get('closed') and len(g.get('geometry_vertices') or ())>=3:
            area=Polygon(g['geometry_vertices']).area
        return area if area and area>0 else None
    redline_area=next((a for g in red if primary_handle and g.get('src_handle')==primary_handle for a in (_red_area(g),) if a),None)
    if redline_area is None:
        areas=[a for g in red for a in (_red_area(g),) if a]
        redline_area=max(areas) if areas else None
    u=units(file.get('units',request['units']),doc.header.get('$INSUNITS'),redline_area,request.get('expected_area_m2'))
    factor=u['factor'];report['units']=u;report['warnings'].extend(u['warnings'])
    # Re-flatten with metre sagitta after unit detection.
    records=[]
    for g in raw:
        pts=[(p[0]*factor,p[1]*factor) for p in g['geometry_vertices']]
        # inventory.geometry was flattened at .01 drawing units: conservative for mm input.
        closed=g['closed'];geom=Polygon(pts) if closed and len(pts)>=3 else LineString(pts)
        for role in g['roles']:
            if role=='redline' and (not closed or not geom.is_valid or geom.area==0):
                raise IngestError('REDLINE_INVALID',g['src_handle']+' 不闭合或自交')
            if not geom.is_valid:
                report['warnings'].append('无效几何 '+g['src_handle']);continue
            r={k:g[k] for k in ('src_file','src_handle','src_layer','from_block','parent_insert')}
            r.update(role=role,geom=geom,outline_kind='exact',area_m2=geom.area,
                     vertices_m=[[p[0]*factor,p[1]*factor] for p in g['vertices']],bulges=g['bulges'])
            if role=='neighbor_bldg' and not closed:
                report['open_houses'].append(dict(handle=g['src_handle'],endpoint_gap_m=Point(pts[0]).distance(Point(pts[-1]))));continue
            records.append(r)
    # Selected special INSERT linework may describe several separate polygons.
    linegroups={}
    for r in records:
        if r['role']=='special_obstacle' and r['geom'].geom_type=='LineString':linegroups.setdefault(r['parent_insert'],[]).append(r)
    for parent,lines in linegroups.items():
        for i,poly in enumerate(polygonize(unary_union([r['geom'] for r in lines]))):
            records.append(dict(lines[0],src_handle=f'{parent}/polygon/{i}',geom=poly,area_m2=poly.area,vertices_m=list(poly.exterior.coords)[:-1]))
    from .outlines import outlines
    parents=sorted({r['parent_insert'] for r in records if r['role']=='special_obstacle' and r['parent_insert']})
    for parent in parents:
        regions=[r for r in records if r['role']=='special_obstacle' and r['parent_insert']==parent and r['geom'].geom_type=='Polygon']
        if not regions:continue
        exact,mainwall=outlines([r['geom'] for r in regions],site.get('mainwall',{}).get('protrusion_max_m',2.))
        wall_layers=site.get('mainwall',{}).get('source_layers',[])
        if wall_layers:
            wall_records=[r for r in records if r['role']=='special_obstacle' and r['parent_insert']==parent and r['src_layer'] in wall_layers and '/polygon/' not in r['src_handle']]
            wall_lines=[r['geom'].boundary if r['geom'].geom_type=='Polygon' else r['geom'] for r in wall_records]
            wall_regions=list(polygonize(unary_union(wall_lines)))
            mainwall=outlines(wall_regions,0)[0]
            report.setdefault('mainwall_sources',[]).append(dict(parent=parent,layers=wall_layers,handles=[r['src_handle'] for r in wall_records],area_m2=mainwall.area,method='仅指定图层闭合线网polygonize；不补线，不并入室外台阶'))
        records=[r for r in records if r not in regions]
        for kind,g in [('exact',exact),('mainwall',mainwall)]:
            records.append(dict(regions[0],src_handle=f'{parent}/{kind}',outline_kind=kind,geom=g,area_m2=g.area,vertices_m=list(g.exterior.coords)[:-1] if g.geom_type=='Polygon' else []))
    for t in texts:t['position']=[v*factor for v in t['position']]
    report['texts']=texts
    report['survey_label_pairs']=survey_labels(texts)
    for anchor in anchors:
        for key in ('drawing_xy','attachment_xy'):anchor[key]=[v*factor for v in anchor[key]]
    report['survey_control_candidates']=anchor_labels(report['survey_label_pairs'],texts,anchors,site.get('control_anchor_tolerance_m',.25))
    report['control_point_note']='无可用测点' if not report['survey_control_candidates'] else '已验证点标记/引线端点'
    unique_polygons={r['src_handle']:r for r in records if r['geom'].geom_type=='Polygon' and r['role'] not in ('partition_outline','partition_candidate')}
    report['dedupe']=classify(list(unique_polygons.values()),site.get('dedupe',{}).get('tol_m',.001))
    report['building_counts']=dict(read=sum(r['role']=='neighbor_bldg' for r in records),unique=sum(r['role']=='neighbor_bldg' and not r.get('duplicate_of') for r in records))
    if report['dedupe']['duplicates']:report['warnings'].append('绘图噪声去重 '+str(report['dedupe']['duplicates']))
    if report['dedupe']['translations']:
        report['warnings'].append('平移副本：须显式指认图层/句柄；'+str(report['dedupe']['translations']))
        if not mapping:raise IngestError('COPY_SELECTION_REQUIRED','平移副本未指认')
    for r in records:
        if r['role']=='neighbor_bldg':
            inside=[t for t in texts if covers_tol(r['geom'],Point(t['position']))]
            r.update(resolve(inside,site['conservative_height_by_band'][site['unknown_height_band']],site.get('floor_height_m',3.),site.get('parapet_m',1.5)))
            use=request.get('neighbor_use_by_handle',{}).get(r['src_handle'],site.get('neighbor_use_by_handle',{}).get(r['src_handle'],site['neighbor_use_assumption']))
            use_text=request.get('neighbor_use_text_by_handle',{}).get(r['src_handle'])
            use_fields=[t for t in inside if use_text and use_text['text'] in t['text']]
            if use_text and not use_fields:raise IngestError('USE_EVIDENCE_MISSING',r['src_handle'])
            if use_fields:use=use_text['use']
            r['use_source_fields']=use_fields
            r.update(use=use,is_residential=use=='residential',sunlight_protected=use=='residential',use_evidence='文字明确' if use_fields else '用户按句柄指认' if r['src_handle'] in {**site.get('neighbor_use_by_handle',{}),**request.get('neighbor_use_by_handle',{})} else '假设：默认按住宅保守')
            from .uses import annotation_use
            r.update(annotation_use(inside))
            if r['height_status']=='unknown' or r['height_conflict']:report['warnings'].append('高度待核 '+r['src_handle']+' '+r['height_note'])
    from .components import separate_nested
    separate_nested(records,site)
    angle=request.get('crs',{}).get('north_angle_deg')
    if angle is not None:north=dict(north_angle_deg=angle,status='user',evidence='用户配置')
    elif doc.header.get('$NORTHDIRECTION',0) != 0:north=dict(north_angle_deg=doc.header['$NORTHDIRECTION'],status='measured',evidence='$NORTHDIRECTION')
    else:
        candidates=[t for t in texts if t['text'].strip()=='北']
        north=dict(north_angle_deg=0,status='inferred',evidence='$NORTHDIRECTION 为默认 0，取坐标北' if doc.header.get('$NORTHDIRECTION')==0 else '发现北字但无可验证方向' if candidates else '无可验证指北针；取坐标北')
        report['warnings'].append('北向推断')
    report['north']=north
    return records,report


def run(request, site, out):
    out=Path(out);inv=inventory_module(request['inventory_script']);all_records={};reports={}
    try:
        for file in request['files']:
            name=Path(file['path']).name
            all_records[name],reports[name]=read_one(file,request,site,inv)
        target=request.get('registration_target',next(iter(all_records)))
        target_red=next((r for r in all_records[target] if r['role']=='redline'),None)
        mode=request.get('control_points',[])
        diagnostics={};control_sets={};survey_fits={}
        for name in all_records:
            candidates=reports[name]['survey_control_candidates'] if mode=='auto' else [dict(drawing_xy=p.get('drawing_xy_m',p.get('drawing_xy')),survey_xy=[p['survey_Y'],p['survey_X']]) for p in mode if p['file']==name]
            control_sets[name]=candidates
            diagnostic=dict(mode=mode if isinstance(mode,str) else 'explicit' if mode else 'disabled',count=len(candidates),control_rmse_m=None,reason='无可用测点；不足2点，回退红线顶点')
            if len(candidates)>=2:
                try:
                    fitted=similarity([p['drawing_xy'] for p in candidates],[p['survey_xy'] for p in candidates])
                    survey_fits[name]=fitted;diagnostic.update(control_rmse_m=fitted['rmse_m'],survey_transform=fitted,reason='控制点拟合成功')
                except IngestError as exc:
                    if mode!='auto':raise
                    probe=similarity([p['drawing_xy'] for p in candidates],[p['survey_xy'] for p in candidates],float('inf'))
                    diagnostic.update(control_rmse_m=probe['rmse_m'],reason='文字插入点不是测点，残差超限，候选拒用并回退红线；'+str(exc))
            diagnostics[name]=diagnostic
        transforms={}
        for name,records in all_records.items():
            red=next((r for r in records if r['role']=='redline'),None)
            if name==target or len(all_records)==1:
                t=dict(scale=1.,R=[[1.,0.],[0.,1.]],t=[0.,0.],rotation_rad=0.,rmse_m=0.,residuals_m=[],note='无需配准' if len(all_records)==1 else '配准目标')
            elif red and target_red:
                t=match_rings(red['vertices_m'],target_red['vertices_m'])
            else:
                if name not in survey_fits or target not in survey_fits:raise IngestError('REGISTRATION_POINTS','多图缺红线或共同控制点 '+name)
                t,_=control_registration(control_sets[name],None,survey_fits[target])
            diagnostic=diagnostics[name]
            diagnostic['redline_transform']=dict(t)
            diagnostic['redline_rmse_m']=t['rmse_m']
            if name in survey_fits and target in survey_fits:
                chosen,_=control_registration(control_sets[name],t,survey_fits[target])
                diagnostic.update(selected='control_points',transform_difference=dict(translation_m=[chosen['t'][i]-t['t'][i] for i in (0,1)],rotation_rad=chosen['rotation_rad']-t['rotation_rad'],scale=chosen['scale']-t['scale']))
                t=chosen
            else:
                diagnostic.update(selected='redline_vertices',transform_difference=None)
                if name in survey_fits:diagnostic['reason']='目标图不足2个可验证控制点，无法转换到目标图面；回退红线'
            t['registration_diagnostics']=diagnostic
            transforms[name]=t
            for r in records:
                r['geom']=apply(r['geom'],t);r['vertices_m']=[list(apply(Point(p),t).coords)[0] for p in r['vertices_m']]
                r['area_m2']=r['geom'].area
                for evidence in r.get('height_source_fields',[]):
                    evidence['position_source_m']=evidence['position']
                    evidence['position']=list(apply(Point(evidence['position']),t).coords)[0]
            dump(out/name/'features.geojson',collection([feature(r['geom'],**{k:v for k,v in r.items() if k!='geom'}) for r in records]))
        from .splits import automatic_splits
        for name, records in all_records.items():
            text_records=[dict(t,position=list(apply(Point(t['position']),transforms[name]).coords)[0]) for t in reports[name]['texts']]
            reviews=automatic_splits(records,text_records,site)
            if reviews:reports[name]['designated_subdivisions']=reviews
            from .outlines import attach_protrusions
            reports[name]['spacing_protrusions']=attach_protrusions(records,site.get('spacing_protrusions',{}))
            records[:]=[r for r in records if r['role']!='partition_candidate']
            dump(out/name/'features.geojson',collection([feature(r['geom'],**{k:v for k,v in r.items() if k!='geom'}) for r in records]))
        # Cross-file translation is independently derived from untransformed rings.
        cross=[]
        names=list(all_records)
        for i,a in enumerate(names):
            for b in names[i+1:]:
                aa=transforms[a];bb=transforms[b]
                if abs(aa['scale']-bb['scale'])<1e-6 and abs(aa['rotation_rad']-bb['rotation_rad'])<1e-6:
                    delta=[bb['t'][j]-aa['t'][j] for j in (0,1)]
                    cross.append(dict(a=a,b=b,translation_m=delta,distance_m=sum(v*v for v in delta)**.5))
        dump(out/'transforms.json',dict(disclaimer='方案示意，非报批',transforms=transforms,cross_file_translation=cross,unit='m'))
        dump(out/'ingest_report.json',reports)
        md=['# DXF清洗报告','方案示意，非报批。单位 m。']
        for name,report in reports.items():
            md += ['\n## '+name,'```json',__import__('json').dumps(report,ensure_ascii=False,indent=2,sort_keys=True),'```']
        (out/'ingest_report.md').write_text('\n'.join(md)+'\n',encoding='utf-8')
        return all_records,reports,transforms
    except IngestError as exc:
        dump(out/'ingest_report.json',dict(status='ERROR',code=exc.code,reason=str(exc),partial=reports))
        (out/'ingest_report.md').write_text('# 清洗拒收\n方案示意，非报批\nERROR '+str(exc)+'\n',encoding='utf-8')
        raise
