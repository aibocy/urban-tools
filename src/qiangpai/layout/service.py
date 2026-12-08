from __future__ import annotations

import math
import time
from pathlib import Path
import numpy as np
import yaml
from shapely.geometry import shape
from shapely.prepared import prep
from .common import (REPO, standard_units_catalog, DISCLAIMER, AREA_BASIS, feature,
                     read_json, write_json, write_csv, number, polygons)
from .geometry import (load_units, standard_floor, transform, classify,
                       spacing_requirement, building_features)
from .metrics import recompute_metrics
from .preview import draw_plan


def resolve_paths(project_dir_or_paths):
    paths = dict(project_dir_or_paths) if isinstance(project_dir_or_paths, dict) else {'project_dir': project_dir_or_paths}
    project = Path(paths.get('project_dir', REPO / 'data/out/AT110310')).resolve()
    defaults = dict(project_dir=project, envelope_path=project/'v3/envelopes.geojson',
                    edge_controls_path=project/'v3/edge_controls.csv',
                    catalog_path=standard_units_catalog(),
                    config_path=REPO/'configs/setbacks_guangzhou.yaml', out_dir=project)
    for key, value in paths.items():
        defaults[key] = Path(value).resolve()
    defaults['massing_dir'] = Path(paths.get('massing_dir', defaults['out_dir']/'massing')).resolve()
    return defaults


def validate_params(params, paths):
    if params is not None and not isinstance(params, dict):
        raise ValueError('强排参数须为字典')
    supplied = dict(params or {})
    allowed = {'band', 'floor_height_m', 'target_height_m', 'unit_codes', 'units_per_floor',
               'core_w', 'core_d', 'efficiency', 'min_spacing_m', 'far_target', 'max_coverage',
               'allow_partial', 'district_code', 'grid_step_m', 'rotation_angles_deg', 'seed'}
    unknown = set(supplied) - allowed
    if unknown:
        raise ValueError('未知强排参数：{}'.format(', '.join(sorted(unknown))))
    config = yaml.safe_load(paths['config_path'].read_text(encoding='utf-8'))
    bands = {b['id']: b['h_m'] for b in config['regulation_bands']}
    targets = {b['id']: b['target_h_m'] for b in config['project_height_targets']}
    defaults = dict(band='H60', floor_height_m=3., units_per_floor=4, core_w=8., core_d=9.,
                    efficiency=.78, min_spacing_m=6., far_target=None, max_coverage=None,
                    allow_partial=False, district_code='other', grid_step_m=5.,
                    rotation_angles_deg=[0., 15., -15.], seed=0, unit_codes=None)
    defaults.update(supplied)
    p = defaults
    if p['band'] not in ('H24', 'H60', 'H100'):
        raise ValueError('band 须为 H24、H60 或 H100')
    if p['district_code'] != 'other':
        raise ValueError('district_code 仅允许 other（本任务不适用旧城区分支）')
    for key in ('allow_partial',):
        if not isinstance(p[key], bool):
            raise ValueError('{} 须为布尔值'.format(key))
    if type(p['units_per_floor']) is not int or p['units_per_floor'] not in (4, 6, 8):
        raise ValueError('units_per_floor 须为 4、6 或 8')
    if isinstance(p['seed'], bool) or not isinstance(p['seed'], int):
        raise ValueError('seed 须为整数；算法不使用随机抽样，保留种子供归档')
    # H100 是 H≥60 的规则列，100 不是项目上限。项目上限显式取配置最高 H100 目标180。
    h100_targets = [b['target_h_m'] for b in config['project_height_targets']
                    if b['maps_to_regulation_band'] == 'H100']
    limit = max(h100_targets) if p['band'] == 'H100' else bands[p['band']]
    p['height_limit_m'] = float(limit)
    p['target_height_m'] = supplied.get('target_height_m', targets['H150_south'] if p['band'] == 'H100' else bands[p['band']])
    p['target_height_m'] = number(p['target_height_m'], 'target_height_m', maximum=limit)
    for key in ('floor_height_m', 'core_w', 'core_d', 'grid_step_m'):
        p[key] = number(p[key], key)
    p['min_spacing_m'] = number(p['min_spacing_m'], 'min_spacing_m', strict=False)
    p['efficiency'] = number(p['efficiency'], 'efficiency', maximum=1)
    for key in ('far_target', 'max_coverage'):
        if p[key] is not None:
            p[key] = number(p[key], key, maximum=1 if key == 'max_coverage' else None)
    p['floors'] = int(math.floor(p['target_height_m'] / p['floor_height_m'] + 1e-10))
    if p['floors'] < 1:
        raise ValueError('目标高度不足一层，请检查层高和限高')
    p['actual_height_m'] = p['floors'] * p['floor_height_m']
    angles = p['rotation_angles_deg']
    if not isinstance(angles, (list, tuple)) or not angles:
        raise ValueError('rotation_angles_deg 须为非空角度列表')
    try:
        angles = [float(v) for v in angles]
    except (TypeError, ValueError):
        raise ValueError('rotation_angles_deg 须为有限角度列表')
    if any(not math.isfinite(v) or abs(v) > 90 for v in angles):
        raise ValueError('旋转角须为 -90 至 90 度的有限值')
    p['rotation_angles_deg'] = sorted(set(angles), key=lambda a: (abs(a), a))
    p['disclaimer'] = DISCLAIMER
    return p


def place(envelope, site_area, templates, params):
    best = None
    prepared = prep(envelope.buffer(.01))
    attempts = []
    for template in templates:
        for angle in params['rotation_angles_deg']:
            rotated = transform(template['geometry'], angle, 0, 0)
            rx0, ry0, rx1, ry1 = rotated.bounds
            x0, y0, x1, y1 = envelope.bounds
            classification = classify(template, params['actual_height_m'], params['floors'], angle)
            candidates = []
            for y in np.arange(y0-ry0, y1-ry1+1e-8, params['grid_step_m']):
                for x in np.arange(x0-rx0, x1-rx1+1e-8, params['grid_step_m']):
                    poly = transform(template['geometry'], angle, float(x), float(y))
                    if prepared.contains(poly):
                        candidates.append((float(x), float(y), poly))
            # 四个确定性扫描起点，选计容最高；平局优先南向、先登记模板。
            for reverse_x, reverse_y in ((False, False), (True, False), (False, True), (True, True)):
                selected = []
                for x, y, poly in sorted(candidates, key=lambda c: (-c[1] if reverse_y else c[1], -c[0] if reverse_x else c[0])):
                    if params['max_coverage'] is not None and (len(selected)+1)*poly.area/site_area > params['max_coverage']+1e-12:
                        continue
                    valid = True
                    for _, _, other in selected:
                        required, _, _ = spacing_requirement(poly, other, classification, params['actual_height_m'], params['min_spacing_m'])
                        if poly.distance(other) + 1e-8 < required:
                            valid = False
                            break
                    if valid:
                        selected.append((x, y, poly))
                        if params['far_target'] is not None and len(selected)*poly.area*params['floors']/site_area >= params['far_target']:
                            break
                gross = len(selected)*template['geometry'].area*params['floors']
                attempts.append(dict(unit_codes=[u['code'] for u in template['units']], angle_deg=angle,
                                     reverse_x=reverse_x, reverse_y=reverse_y, building_count=len(selected),
                                     gross_floor_area_m2=gross, candidate_count=len(candidates)))
                if best is None or gross > best['gross'] + 1e-7:
                    best = dict(gross=gross, selected=selected, template=template,
                                angle=angle, classification=classification)
    if best is None or not best['selected']:
        raise ValueError('选定包络内无满足间距及密度约束的可行楼栋；未发布默认方案')
    best['attempts'] = attempts
    return best


def export_dxf(data, path):
    import ezdxf
    doc = ezdxf.new('R2010')
    doc.units = 6
    layers = sorted(set(f['properties']['layer'] for f in data['features']))
    for layer in layers + ['QP_NOTE']:
        doc.layers.new(layer)
    model = doc.modelspace()
    for f in data['features']:
        p, geom = f['properties'], shape(f['geometry'])
        elevations = [0.]
        if p['layer'] == 'QP_FLOOR':
            height = next(b['properties']['floor_height_m'] for b in data['features']
                          if b['properties']['layer'] == 'QP_BLDG' and b['properties']['bldg_id'] == p['bldg_id'])
            elevations = [i*height for i in range(p['floors'])]
        for elevation in elevations:
            for poly in polygons(geom):
                for ring in [poly.exterior] + list(poly.interiors):
                    model.add_lwpolyline(list(ring.coords)[:-1], close=True,
                                         dxfattribs={'layer': p['layer'], 'elevation': elevation})
            if geom.geom_type == 'LineString':
                model.add_lwpolyline(list(geom.coords), dxfattribs={'layer': p['layer']})
    site = next(shape(f['geometry']) for f in data['features'] if f['properties']['layer'] == 'SITE_BOUNDARY')
    model.add_mtext(DISCLAIMER, dxfattribs={'layer': 'QP_NOTE', 'char_height': 1.2,
                                          'insert': (site.bounds[0], site.bounds[1]-5)})
    doc.saveas(str(path))


def run_massing(project_dir_or_paths, params=None):
    """纯 Python 服务入口，返回可 JSON 序列化的路径/指标字典；无需 web 框架。"""
    started = time.perf_counter()
    paths = resolve_paths(project_dir_or_paths)
    supplied = dict(params or {})
    mode = supplied.pop('mode', None)
    if mode == 'unitlib_target' or supplied.get('band') == 'TARGET' or 'target_gfa_m2' in supplied:
        from .target import run_target
        if 'massing_dir' not in (project_dir_or_paths if isinstance(project_dir_or_paths, dict) else {}):
            paths['massing_dir'] = paths['massing_dir'] / 'target'
        return run_target(paths, dict(supplied, mode='unitlib_target'))
    if mode not in (None, 'legacy_rect'):
        raise ValueError('未知强排模式')
    p = validate_params(supplied, paths)
    source = read_json(paths['envelope_path'])
    by_layer = {}
    for f in source['features']:
        by_layer.setdefault(f['properties']['layer'], []).append(f)
    selected = by_layer.get('ENV_'+p['band'], [])
    sites = by_layer.get('SITE_BOUNDARY', [])
    if len(selected) != 1 or len(sites) != 1:
        raise ValueError('输入需要唯一 SITE_BOUNDARY 与选定 ENV_{}'.format(p['band']))
    envelope, site = shape(selected[0]['geometry']), shape(sites[0]['geometry'])
    if any(g.is_empty or not g.is_valid or g.area <= 0 for g in (envelope, site)):
        raise ValueError('用地或包络几何无效/为空')
    if not envelope.within(site.buffer(.01)):
        raise ValueError('包络超出用地边界，请核对上游文件')
    units = load_units(paths['catalog_path'], p['unit_codes'], p['allow_partial'])
    p['unit_codes'] = [u['code'] for u in units]
    templates = [standard_floor([u], p['units_per_floor'], p['core_w'], p['core_d']) for u in units]
    if len(units) > 1:
        templates.append(standard_floor(units, p['units_per_floor'], p['core_w'], p['core_d']))
    choice = place(envelope, site.area, templates, p)
    assumptions = [
        '核心筒 {}×{}m 为假设矩形；未校核交通疏散与结构'.format(p['core_w'], p['core_d']),
        '得房率 {} 为假设，仅用于估算可售面积，不乘入计容'.format(p['efficiency']),
        '标准层为单排 N 户、核心筒居中、南墙齐平，外包矩形空隙按公区计入；未设计走廊',
        '窗位假设：每户南向外墙最长边中点；全楼同一标准层',
        '阳台占位随 floor_outline 全投影计入；未另加阳台半计，实际审批计容规则待核',
        '地面同高、首层地坪0；坐标+Y为真北假设，待测绘配准确认',
        '附表五（二）同红线居住；H1取较高实际楼高；斜对投影不明按南/东较严值',
        '附表五表注超尺寸按长边：本版取两个方向较严值，复杂图例待核',
        '网格扫描为启发式，比较同型与循环混型模板、旋转及四扫描起点，不保证全局最优',
        'far_target 仅为停止加楼的目标（可超过一栋量）；未给定时仅报算出值、不判目标达标',
        'H100 为 H≥60 规则档：默认150m，上限取配置该档最高项目目标180m；H60上限59m',
        '周边邻栋仅在日照中作为遮挡体，不评价其自身受照及建前建后变化；规划综合合规待复核']
    p.update(assumptions=assumptions, source_paths={k: str(v) for k, v in paths.items()},
             area_basis=AREA_BASIS, selected_template_codes=[u['code'] for u in choice['template']['units']],
             selected_rotation_deg=choice['angle'], search_attempts=choice['attempts'])
    features = []
    for f in sites + selected + by_layer.get('NEIGHBOR_BLDG', []) + by_layer.get('ROAD_EDGE', []):
        features.append(feature(f['properties']['layer'], shape(f['geometry']),
                                **{k: v for k, v in f['properties'].items() if k not in ('layer', 'disclaimer')}))
    for i, (x, y, poly) in enumerate(choice['selected'], 1):
        if not poly.within(envelope.buffer(.01)):
            raise RuntimeError('内部验收失败：楼栋超出包络，未发布')
        features.extend(building_features(choice['template'], choice['angle'], x, y, i, p, choice['classification']))
    data = dict(type='FeatureCollection', disclaimer=DISCLAIMER,
                properties=dict(band=p['band'], unit='m', coordinate_space='c_7m',
                                envelope_path=str(paths['envelope_path']), assumptions=assumptions,
                                area_basis=AREA_BASIS), features=features)
    metrics = recompute_metrics(data)
    spacing_rows = []
    buildings = [f for f in features if f['properties']['layer'] == 'QP_BLDG']
    for i, a in enumerate(buildings):
        for b in buildings[i+1:]:
            ga, gb = shape(a['geometry']), shape(b['geometry'])
            required, cite, formula = spacing_requirement(ga, gb, choice['classification'],
                                                         max(a['properties']['height_m'], b['properties']['height_m']), p['min_spacing_m'])
            measured = ga.distance(gb)
            if measured + 1e-8 < required:
                raise RuntimeError('内部验收失败：楼栋间距不足，未发布')
            spacing_rows.append({'楼栋对': a['properties']['bldg_id']+' / '+b['properties']['bldg_id'],
                                 '规则表及行列引用': cite, '要求间距米': required, '实测间距米': measured,
                                 '计算原式': formula, '结论': '满足本资料间距值' if '兜底' not in formula else '兜底满足，条文待复核',
                                 '声明': DISCLAIMER})
    out = paths['massing_dir']
    out.mkdir(parents=True, exist_ok=True)
    write_json(out/'massing.geojson', data)
    export_dxf(data, out/'massing.dxf')
    fields = ['楼栋', '栋数', '层数', '高度米', '户数', '基底面积平方米', AREA_BASIS,
              '估算户内使用面积=套内面积合计', '按假设得房率估算可售面积平方米', '用地面积平方米', '容积率',
              '建筑密度', '计容口径', '假设清单', '声明']
    rows = []
    for b in metrics['buildings'] + [dict(bldg_id='合计', floors='', height_m='', units=metrics['total_units'], **{k: metrics[k] for k in ('footprint_m2', 'gross_floor_area_m2', 'indoor_area_m2', 'estimated_saleable_area_m2')})]:
        rows.append(dict(zip(fields, [b['bldg_id'], metrics['building_count'] if b['bldg_id']=='合计' else 1,
                                      b['floors'], b['height_m'], b['units'], b['footprint_m2'], b['gross_floor_area_m2'],
                                      b['indoor_area_m2'], b['estimated_saleable_area_m2'], site.area,
                                      metrics['far'] if b['bldg_id']=='合计' else b['gross_floor_area_m2']/site.area,
                                      metrics['coverage'] if b['bldg_id']=='合计' else b['footprint_m2']/site.area,
                                      AREA_BASIS, '；'.join(assumptions), DISCLAIMER])))
    write_csv(out/'metrics.csv', fields, rows)
    write_csv(out/'spacing_check.csv', ['楼栋对', '规则表及行列引用', '要求间距米', '实测间距米', '计算原式', '结论', '声明'], spacing_rows)
    write_json(out/'params.json', p)
    draw_plan(data, out/'massing.svg')
    duration = time.perf_counter()-started
    report = ['# 强排计算报告', '', DISCLAIMER, '', '## 输入与适用范围',
              '包络来源：`{}`，选定 {}，包络面积 {:.3f}㎡，SITE {:.3f}㎡。未读取 CAD 成果调参。'.format(paths['envelope_path'], p['band'], envelope.area, site.area),
              '条文来源：skill 19 广州退距退界2019 第35、55条、附表五（二）及表注；district_code=other。版本仅按所给2019摘录，未声称现行综合合规。',
              '复用 qiangpai.v3.rules.spacing/is_highrise（已在 Python3.8 导入验证）；GeoJSON读取独立于旧 schema。',
              '## 参数与面积口径',
              '目标高度{}m，上限{}m；层高{}m，floor取整{}层，实际{}m。'.format(p['target_height_m'], p['height_limit_m'], p['floor_height_m'], p['floors'], p['actual_height_m']),
              AREA_BASIS+' = 外包标准层投影×层数；不乘得房率。阳台占位全投影随外包计入，无另外半计增项，非正式面积核定。',
              '估算户内使用面积= catalog.area_sqm_nei 逐户逐层求和；按得房率估算可售面积=计容×efficiency，二者分列，不混同。',
              '## 计算结果',
              '{}栋；{}户；基底{:.3f}㎡；计容{:.3f}㎡；容积率{:.5f}；密度{:.3%}；套内面积{:.3f}㎡；得房率估算可售{:.3f}㎡。'.format(metrics['building_count'], metrics['total_units'], metrics['footprint_m2'], metrics['gross_floor_area_m2'], metrics['far'], metrics['coverage'], metrics['indoor_area_m2'], metrics['estimated_saleable_area_m2']),
              '所选户型{}；角度{}°；{}次扫描比较，计容优先、平局优先较小转角。用时{:.2f}s。'.format(p['selected_template_codes'], choice['angle'], len(choice['attempts']), duration),
              '## 验收与限制', '全部楼栋 within(包络.buffer(0.01m))；{}个建筑对全部满足要求，引用及原式见 spacing_check.csv；单栋时空表为无建筑对。metrics 可从 GeoJSON 独立复算。'.format(len(spacing_rows)),
              '图层 QP_BLDG / QP_FLOOR / QP_UNIT / QP_CORE 与 ENV 底图已导出；QP_FLOOR 含各层 Z 标高，户型/核心筒为标准层平面。',
              '## 假设与缺项'] + ['- '+v for v in assumptions]
    (out/'report.md').write_text('\n\n'.join(report)+'\n', encoding='utf-8')
    artifacts = {f.name: str(f.resolve()) for f in out.iterdir() if f.is_file()}
    return dict(status='completed', band=p['band'], output_dir=str(out), artifacts=artifacts,
                metrics=metrics, params=p, warnings=assumptions, elapsed_seconds=duration, disclaimer=DISCLAIMER)
