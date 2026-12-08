"""P2 library readiness gate. Never invent a standard floor or counted area.

The delivered library contains single-unit envelopes, not building templates.
This service deliberately returns a restricted, empty result until authenticated
standard floors are available. It does not claim to implement floor assembly.
"""
import hashlib
import os
from pathlib import Path

from shapely.geometry import Polygon, mapping, shape, box
from shapely.ops import unary_union

from .common import REPO, DISCLAIMER, read_json, number
from .north import to_north


DEFAULT_OPTIONS = dict(typologies=['T4'], area_min=40, area_max=150,
                       forms=['slab', 'tower'], axes=['NS'], floor_preference=20)


def validate_options(value=None):
    if value is not None and not isinstance(value, dict):
        raise ValueError('强排偏好须为对象')
    supplied = value or {}
    if set(supplied) - set(DEFAULT_OPTIONS):
        raise ValueError('未知强排参数：' + '、'.join(sorted(set(supplied) - set(DEFAULT_OPTIONS))))
    o = {**DEFAULT_OPTIONS, **supplied}
    for key, choices, label in [('typologies', {'T2', 'T3', 'T4'}, '楼型'),
                                 ('forms', {'slab', 'tower'}, '板塔'),
                                 ('axes', {'NS', 'EW'}, '朝向')]:
        values = o[key]
        if (not isinstance(values, list) or not values
                or any(not isinstance(v, str) or v not in choices for v in values)
                or len(values) != len(set(values))):
            raise ValueError(label + '须选择有效且不重复的列表')
        o[key] = list(values)
    o['area_min'] = number(o['area_min'], '户型面积下限')
    o['area_max'] = number(o['area_max'], '户型面积上限', minimum=o['area_min'], strict=False)
    floors = o['floor_preference']
    if type(floors) is not int or not 1 <= floors <= 100:
        raise ValueError('层数偏好须为1至100的整数')
    return o


def catalog_path():
    """Full sibling library by default; explicit QP_STANDARD_UNITS takes priority."""
    directory = os.environ.get('QP_STANDARD_UNITS')
    if directory:
        return Path(directory).expanduser().resolve() / 'catalog.json'
    full = REPO.parent / 'standard_units/catalog.json'
    return full if full.is_file() else REPO / 'data/standard_units/catalog.json'


def audit_library(options=None, path=None):
    o = validate_options(options)
    path = Path(path) if path is not None else catalog_path()
    catalog = read_json(path)
    rows, excluded = [], []
    for index, unit in enumerate(catalog['units']):
        lo, hi = map(float, unit['area_band'].split('-'))
        reason = None
        # Require the complete catalog band inside the requested range. No
        # midpoint is promoted into an exact building-area measurement.
        if lo < o['area_min'] or hi > o['area_max']:
            reason = '建筑面积档不完全落入所选范围'
        geometry = unit.get('geometry') or {}
        if geometry.get('unit') not in ('mm', 'm'):
            raise ValueError('户型几何单位须为mm或m：' + unit['code'])
        scale = .001 if geometry['unit'] == 'mm' else 1.
        lines = {}
        for key in ['unit_outline', 'floor_outline']:
            ring = geometry.get(key)
            if not ring:
                reason = '缺少' + key
                continue
            polygon = Polygon([(x*scale, y*scale) for x, y in ring])
            if polygon.is_empty or not polygon.is_valid or polygon.area <= 0:
                raise ValueError('户型几何无效：' + unit['code'] + '/' + key)
            lines[key] = polygon
        if reason:
            excluded.append(dict(code=unit['code'], reason=reason))
            continue
        rows.append(dict(code=unit['code'], catalog_index=index,
                         catalog_path=str(path.resolve()), source_page=unit.get('source_page_file'),
                         source_geojson=str((path.parent/'geojson'/f"{unit['code']}.geojson").resolve()),
                         geometry_status=unit.get('geometry_status'),
                         geometry_method=geometry.get('method'),
                         outline_scope=geometry.get('floor_outline_scope'),
                         area_band_m2=[lo, hi], building_area_m2=unit.get('area_sqm_building'),
                         indoor_area_catalog_m2=unit.get('area_sqm_nei'),
                         outlines_m={k: mapping(g) for k, g in lines.items()},
                         outline_areas_m2={k: g.area for k, g in lines.items()},
                         note='单套真实库几何，非T2/T3/T4完整标准层；含阳台外包面积不是计容面积'))
    return dict(catalog_path=str(path.resolve()), sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                total_units=len(catalog['units']), selected_units=rows, excluded_units=excluded,
                standard_floor_records=len(catalog.get('floors', [])),
                exact_building_area_missing=sum(u.get('area_sqm_building') is None for u in catalog['units']))


def envelope_distance_audit(features, site, options):
    """Measure the consumed P1 feasible sets, not a nonexistent new scheme.

    Directional cells are taken verbatim from the frozen P1 export. Measurements
    use actual wall distances, with no buffer-containment surrogate.
    """
    rows=[]
    angle=site['north_angle_deg']
    neighbors={n['src_handle']:n for n in site['neighbors']}
    exclusions={}
    for f in features:
        p=f['properties']
        if p.get('kind')=='neighbor_exclusion':
            exclusions[(p['h_band'],p['orientation'],p['form'],p['source_id'])]=p['directional_cells']
    for f in features:
        p=f['properties']
        if (p.get('kind')!='buildable_by_form' or p.get('orientation') not in options['axes']
                or p.get('form') not in options['forms']):continue
        area=to_north(shape(f['geometry']),angle)
        if area.is_empty:continue
        for handle,n in neighbors.items():
            key=(p['h_band'],p['orientation'],p['form'],handle)
            if key not in exclusions:raise ValueError('P1成果缺少邻栋方向约束：'+handle)
            cells=exclusions[key]
            wall=to_north(shape(n.get('spacing_measurement_geom',n['geom'])),angle)
            x0,y0,x1,y1=wall.bounds;a,b,c,d=area.bounds
            xs=[min(a,x0)-1,x0,x1,max(c,x1)+1]
            ys=[min(b,y0)-1,y0,y1,max(d,y1)+1]
            for ix in range(3):
                for iy in range(3):
                    piece=area.intersection(box(xs[ix],ys[iy],xs[ix+1],ys[iy+1]))
                    if piece.geom_type=='GeometryCollection':piece=unary_union([g for g in piece.geoms if g.area>0])
                    if piece.area==0:continue
                    dirs=(list(cells) if ix==iy==1 else
                          [('N' if iy==0 else 'S')] if ix==1 else
                          [('E' if ix==0 else 'W')] if iy==1 else
                          ['N' if iy==0 else 'S','E' if ix==0 else 'W'])
                    selected=[cells[k] for k in dirs]
                    blocked=any(cell['blocked'] for cell in selected)
                    required=None if blocked else max(cell['L_m'] for cell in selected)
                    measured=piece.distance(wall)
                    rows.append(dict(height_band=p['h_band'],orientation=p['orientation'],form=p['form'],
                                     neighbor_id=handle,sectors=dirs,required_m=required,measured_m=measured,
                                     cells=selected,scope='冻结P1可建区到邻楼外轮廓，非新方案实测',
                                     status='FAIL' if blocked or measured<required-1e-6 else 'P1_DISTANCE_OK'))
    return rows


def run_p2(p1_directory, options=None, *, target_gfa_m2, library_path=None):
    """Importable, deterministic service for frozen or uploaded M0/P1 output.

    Zero below means *no buildings generated*. Capacity remains unknown; an
    empty scheme is never evidence that the parcel cannot reach its target.
    """
    o = validate_options(options)
    target = number(target_gfa_m2, '住宅计容目标')
    root = Path(p1_directory)
    fs = read_json(root/'site_conditions_oriented.geojson')['features']
    site = read_json(root/'site_input.json')
    library = audit_library(o, library_path)
    scenarios = []
    for f in fs:
        p = f['properties']
        if (p.get('kind') != 'buildable_by_form' or p.get('orientation') not in o['axes']
                or p.get('form') not in o['forms']):
            continue
        g = shape(f['geometry'])
        scenarios.append(dict(height_band=p['h_band'], orientation=p['orientation'], form=p['form'],
                              buildable_area_m2=g.area, geometry=f['geometry'],
                              status='受限', generated_buildings=0))
    if not scenarios:
        raise ValueError('P1成果缺少所选朝向/板塔的分档可建包络，请先运行P1')
    missing = [dict(code='STANDARD_FLOOR_MISSING', typologies=o['typologies'],
                    reason='库中仅有单套几何，缺完整标准层、交通核与确认的unit_slots；不采用假核拼装'),
               dict(code='COUNTED_AREA_MISSING', reason='精确建筑面积及阳台/公摊计容口径缺失，不用面积档中值或套内÷系数推算')]
    if library['standard_floor_records']:
        missing[0] = dict(code='STANDARD_FLOOR_REVIEW_REQUIRED',
                          reason='检测到新增floors资料；当前入口尚未实现完整标准层导入与搜索，须补充实现及验收')
    if not library['selected_units']:
        missing.insert(0, dict(code='UNIT_FILTER_EMPTY', reason='面积偏好筛选后无适用单套户型'))
    controls = []
    for axis in o['axes']:
        path = root/'orientations'/axis/'edge_controls_by_form.json'
        if not path.is_file():
            raise ValueError('P1成果缺少逐边控制：' + axis)
        for c in read_json(path):
            if c.get('form') in o['forms'] and c.get('applicable'):
                controls.append(dict(c, orientation=axis, measured_m=c.get('neighbor_distance_m'),
                                     measurement_scope='现状邻栋到界线；尚无新排楼栋实测，不能判方案PASS'))
    historical = root/'scheme_consistency.json'
    return dict(status='受限', implementation_status='标准层强排未完成：库资料不足',
                disclaimer=DISCLAIMER, options=o, target_gfa_m2=target,
                generated_gfa_m2=0., generated_gap_m2=target,
                target_reached=False, achievable_gfa_m2=None, achievable_gap_m2=None,
                area_basis='0仅为本次未生成楼栋的计容合计，不是地块可达容量；outline面积不作计容',
                buildings=dict(type='FeatureCollection', features=[]),
                validation=dict(status='NOT_RUN', reason='无完整标准层，未生成可校核楼栋；不以空集不变量冒称通过'),
                envelope_neighbor_checks=envelope_distance_audit(fs,site,o),
                library=library, missing_or_inapplicable=missing, scenarios=scenarios,
                bottlenecks=controls, project=site['project_id'],
                historical_scheme_checks=read_json(historical) if historical.exists() else [],
                limitations=['未进行非空方案搜索，不能证明目标可达或不可达',
                             'T4板塔必须按完整标准层MBR及各立面高宽比判定，目前待定',
                             'P3日照未验收；保留P1全部已知差异与旧方案FAIL'])
