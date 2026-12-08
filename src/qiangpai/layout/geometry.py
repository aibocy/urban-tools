from __future__ import annotations

import math
from shapely import affinity
from shapely.geometry import Polygon, box, Point
from .common import read_json, feature
from qiangpai.v3.rules import spacing, is_highrise


def load_units(catalog_path, codes=None, allow_partial=False):
    catalog = read_json(catalog_path)
    all_units = {u['code']: u for u in catalog['units']}
    if codes is None:
        codes = [u['code'] for u in catalog['units'] if u['geometry_status'] == 'ok']
    if not isinstance(codes, (list, tuple)) or not codes or len(set(codes)) != len(codes):
        raise ValueError('unit_codes 须为非空且不重复的户型编号列表')
    units = []
    for code in codes:
        if code not in all_units:
            raise ValueError('未知户型编号：{}'.format(code))
        unit = all_units[code]
        status = unit.get('geometry_status')
        if status != 'ok' and not (allow_partial and status == 'partial'):
            raise ValueError('户型 {} 为 {}，partial 需 allow_partial=true'.format(code, status))
        if unit['geometry'].get('unit') != 'mm':
            raise ValueError('户型 {} 几何单位须明确为 mm'.format(code))
        poly = Polygon([(x * .001, y * .001) for x, y in unit['geometry']['floor_outline']])
        if not poly.is_valid or poly.is_empty or poly.area <= 0:
            raise ValueError('户型 {} 外轮廓无效'.format(code))
        if unit.get('area_sqm_nei') is None:
            raise ValueError('户型 {} 缺少套内面积，不能静默估算'.format(code))
        poly = affinity.translate(poly, -poly.bounds[0], -poly.bounds[1])
        units.append(dict(code=code, geometry=poly, indoor_area_m2=unit['area_sqm_nei'],
                          geometry_status=status))
    return units


def standard_floor(units, count, core_w, core_d):
    """单排户型南墙齐平；中间核心筒；外包矩形空隙作为假设公区。"""
    placed = []
    cursor = 0.
    core = None
    for i in range(count):
        if i == count // 2:
            core = box(cursor, 0, cursor + core_w, core_d)
            cursor += core_w
        unit = units[i % len(units)]
        poly = affinity.translate(unit['geometry'], cursor, 0)
        # 东西镜像保持南墙朝向，显式保留几何变换。
        if i >= count // 2:
            poly = affinity.scale(poly, xfact=-1, yfact=1, origin=poly.centroid)
        south_edges = [(a, b) for a, b in zip(list(poly.exterior.coords), list(poly.exterior.coords)[1:])
                       if abs(a[1] - poly.bounds[1]) < 1e-8 and abs(b[1] - poly.bounds[1]) < 1e-8]
        if not south_edges:
            raise ValueError('户型 {} 未取到南向外墙边，不能静默补窗'.format(unit['code']))
        a, b = max(south_edges, key=lambda ab: abs(ab[1][0] - ab[0][0]))
        placed.append(dict(unit_id='U{:02d}'.format(i + 1), code=unit['code'], geometry=poly,
                           window_xy=((a[0] + b[0]) / 2, (a[1] + b[1]) / 2),
                           indoor_area_m2=unit['indoor_area_m2']))
        cursor = poly.bounds[2]
    depth = max([core_d] + [u['geometry'].bounds[3] for u in placed])
    return dict(geometry=box(0, 0, cursor, depth), core=core, units=placed,
                width=cursor, depth=depth,
                indoor_area_m2=sum(u['indoor_area_m2'] for u in placed))


def transform(geometry, angle, x, y):
    return affinity.translate(affinity.rotate(geometry, angle, origin=(0, 0)), x, y)


def classify(template, height, floors, angle):
    # 第55条居住高层按层数；各立面高宽比均>3/2才为塔式。
    high = is_highrise('residential', height, floors)
    width, depth = template['width'], template['depth']
    physical = 'tower' if height / max(width, depth) > 1.5 else 'slab'
    effective = physical
    note = '第55条：居住高层按≥10层，各立面高宽比均>3/2为塔式'
    oversized = high and physical == 'tower' and max(width, depth) > 40
    if oversized:
        effective = 'slab'
        note += '；附表五表注：塔式边长>40m按板式长边计算'
    if high and effective == 'slab' and min(width, depth) > 20:
        oversized = True
        note += '；附表五表注：高层板式短边>20m按长边计算'
    if not high and min(width, depth) > 14:
        oversized = True
        note += '；附表五表注：低多层短边>14m按长边计算'
    long_axis_angle = angle if width >= depth else angle + 90
    ns = abs(math.cos(math.radians(long_axis_angle))) >= abs(math.sin(math.radians(long_axis_angle))) - 1e-10
    row = 4 if high and effective == 'tower' else (2 if high else 0) + (0 if ns else 1)
    col = 8 if high and effective == 'tower' else (4 if high else 0) + (0 if ns else 2)
    return dict(row=row, col=col, physical_form=physical, spacing_form=effective, note=note,
                conservative_directions=oversized)


def spacing_requirement(a, b, classification, height, minimum):
    """相同朝向标准层：包围盒投影重叠取相应方向；斜对不明取南/东较严值。"""
    ax0, ay0, ax1, ay1 = a.bounds
    bx0, by0, bx1, by1 = b.bounds
    overlap_x = min(ax1, bx1) - max(ax0, bx0) > 1e-8
    overlap_y = min(ay1, by1) - max(ay0, by0) > 1e-8
    directions = [0] if overlap_x and not overlap_y else [1] if overlap_y and not overlap_x else [0, 1]
    if classification['conservative_directions']:
        directions = [0, 1]
    values = []
    for direction in directions:
        value, cite, formula = spacing('residential', classification['row'],
                                       classification['col'] + direction, height, 'other')
        if value is None:
            # 无明确值时仅作兜底，不能声称法规确定性通过。
            value = minimum
            formula += '；未取到表行列，按 min_spacing_m 兜底；需复核'
        values.append((value, cite, formula))
    chosen = max(v[0] for v in values)
    return max(minimum, chosen), '；'.join(v[1] for v in values), '；'.join(v[2] for v in values)


def building_features(template, angle, x, y, index, params, classification):
    identifier = 'B{:03d}'.format(index)
    poly = transform(template['geometry'], angle, x, y)
    floors = params['floors']
    properties = dict(bldg_id=identifier, floors=floors, height_m=params['actual_height_m'],
                      floor_height_m=params['floor_height_m'], units_per_floor=params['units_per_floor'],
                      unit_codes=[u['code'] for u in template['units']],
                      efficiency=params['efficiency'], indoor_area_per_floor_m2=template['indoor_area_m2'],
                      rotation_deg=angle, physical_form=classification['physical_form'],
                      spacing_form=classification['spacing_form'], classification_note=classification['note'])
    result = [feature('QP_BLDG', poly, **properties),
              feature('QP_FLOOR', poly, bldg_id=identifier, floors=floors, elevation_m=0),
              feature('QP_CORE', transform(template['core'], angle, x, y),
                      bldg_id=identifier, floors=floors, assumption='参数化核心筒假设')]
    theta = math.radians(angle)
    for unit in template['units']:
        point = transform(Point(unit['window_xy']), angle, x, y)
        result.append(feature('QP_UNIT', transform(unit['geometry'], angle, x, y),
                              bldg_id=identifier, unit_id=unit['unit_id'], unit_code=unit['code'],
                              floors=floors, indoor_area_m2=unit['indoor_area_m2'],
                              window_xy=[point.x, point.y], window_normal=[math.sin(theta), -math.cos(theta)],
                              window_assumption='南向外墙最长边中点，窗位假设；每户一主窗'))
    return result
