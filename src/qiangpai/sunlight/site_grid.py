"""场地日照分析核心（方案示意）：基于现有 NOAA 真太阳时与棱柱射线核心计算场地日照色带与有日照净可建。

规则遵循广州示例包（《广州市国土空间规划条例实施办法》送审稿、《广州市建筑日照管理办法（试行）》
征求意见稿及 GB 55038 / GB 50180-2018 / GB/T 50947-2014 摘录）。
方案示意，非审定日照报告；未经住建部审定软件标定，不得作为报批结论。
"""
from __future__ import annotations

import math
import platform
import time
from datetime import date
from pathlib import Path
from typing import Any

import numpy as np
import shapely
from shapely.geometry import GeometryCollection, MultiPolygon, Point, Polygon, box, mapping, shape
from shapely.ops import unary_union
from shapely.prepared import prep

from qiangpai.layout.common import number, polygons, read_json
from .raycast import compile_obstacle, cross, qualifying_intervals
from .solar import SOURCE, solar_terms, sun_vectors, true_to_beijing_minutes

SITE_DISCLAIMER = '方案示意，非审定日照报告；未经住建部审定软件标定，不得作为报批结论。'
DRAFT_NOTICE = (
    '地方规则暂按广州示例包（《广州市国土空间规划条例实施办法》送审稿、'
    '《广州市建筑日照管理办法（试行）》征求意见稿），非已生效正式文本；'
    '实施前须核对最终发布文本、适用日期与规划条件。'
)
GZ_SKILL_LON = 113.0 + 14.0 / 60.0  # E113°14′
GZ_SKILL_LAT = 23.0 + 8.0 / 60.0    # N23°08′

# 场地日照有效时数色带（0~≥8 h）：低时数红 → 橙红 → 黄 → 绿（≥3 h 达标线）→ 青 → 蓝 → 品红（高时数统一品红）
COLOR_RAMP: list[list[int]] = [
    [255,  32,  32, 245],  # 0–1h 红 #FF2020
    [255, 122,  62, 245],  # 1–2h 橙红（红黄过渡）
    [255, 255,  62, 245],  # 2–3h 黄 #FFFF3E
    [ 48, 255,  48, 245],  # 3–4h 绿 #30FF30（大寒 ≥3h 达标线）
    [ 44, 255, 255, 245],  # 4–5h 青 #2CFFFF
    [ 35,  35, 255, 245],  # 5–6h 蓝 #2323FF
    [255,  39, 255, 245],  # 6–7h 品红 #FF27FF
    [255,  39, 255, 245],  # 7–8h 品红
    [255,  39, 255, 245],  # ≥8h 品红
]

BAND_LABELS: list[str] = [
    '0–1 h',
    '1–2 h',
    '2–3 h',
    '3–4 h',
    '4–5 h',
    '5–6 h',
    '6–7 h',
    '7–8 h',
    '≥ 8 h',
]

STANDARDS: dict[str, dict[str, Any]] = {
    'dahan': {
        'id': 'dahan',
        'name': '大寒日',
        'date': '2001-01-20',
        'start_time': '08:00',
        'end_time': '16:00',
        'default_required_hours': 3.0,
        'use_note': '广州新建住宅默认大寒日 ≥3 h；旧区改建新建住宅 ≥1 h 须满足旧区认定及专项论证并手动确认，系统不自动降标。',
    },
    'dongzhi': {
        'id': 'dongzhi',
        'name': '冬至日',
        'date': '2001-12-22',
        'start_time': '09:00',
        'end_time': '15:00',
        'default_required_hours': 2.0,
        'use_note': '广州示例：中小学普通教室/医院病房/国标老年人居住建筑冬至日 ≥2 h，托幼生活用房底层满窗 ≥3 h（不得默认 1 h；场地平面网格不代替满窗判定）。',
    },
}


def _parse_hhmm(raw: str, key: str) -> int:
    try:
        parts = str(raw).split(':')
        if len(parts) != 2:
            raise ValueError()
        hour, minute = int(parts[0]), int(parts[1])
        if not (0 <= hour <= 24 and 0 <= minute < 60 and (hour < 24 or minute == 0)):
            raise ValueError()
        return hour * 60 + minute
    except (AttributeError, TypeError, ValueError) as exc:
        raise ValueError(f'{key} 须为有效 HH:MM') from exc


def validate_site_params(params: dict[str, Any] | None = None) -> dict[str, Any]:
    """校验并标准化场地日照参数，严格执行 skill 口径（步长 ≤1 min、连续 ≥5 min、不自动降标）。"""
    if params is not None and not isinstance(params, dict):
        raise ValueError('场地日照参数须为字典')
    raw = dict(params or {})

    std_key = str(raw.get('standard') or 'dahan').strip().lower()
    if std_key in ('大寒日', '大寒'):
        std_key = 'dahan'
    elif std_key in ('冬至日', '冬至'):
        std_key = 'dongzhi'
    if std_key not in STANDARDS:
        raise ValueError('标准日须为 dahan（大寒日）或 dongzhi（冬至日）')
    std_cfg = STANDARDS[std_key]

    defaults: dict[str, Any] = {
        'standard': std_key,
        'standard_name': std_cfg['name'],
        'city_pack': 'guangzhou_example',
        'city_pack_label': '暂按广州示例包（送审稿/征求意见稿）',
        'longitude': 113.33,
        'latitude': 23.13,
        'north_angle_deg': 0.0,
        'date': std_cfg['date'],
        'start_time': std_cfg['start_time'],
        'end_time': std_cfg['end_time'],
        'step_minutes': 1.0,
        'minimum_continuous_minutes': 5.0,
        'required_hours': std_cfg['default_required_hours'],
        'old_city_1h_confirmed': False,
        'grid_spacing_m': 3.0,
        'allow_coarse_preview': False,
        'sample_height_m': 0.9,
        'missing_neighbor_policy': 'exclude',
        'assumed_neighbor_height_m': None,
        'include_proposed': False,
    }
    allowed = set(defaults)
    unknown = set(raw) - allowed
    if unknown:
        raise ValueError('未知场地日照参数：' + '、'.join(sorted(unknown)))

    p = dict(defaults)
    for k, v in raw.items():
        if v is not None:
            p[k] = v
    p['standard'] = std_key
    p['standard_name'] = std_cfg['name']

    p['longitude'] = number(p['longitude'], '经度', -180, strict=False, maximum=180)
    p['latitude'] = number(p['latitude'], '纬度', -89.9, strict=False, maximum=89.9)
    p['north_angle_deg'] = number(p['north_angle_deg'], '北向角', -360, strict=False, maximum=360)

    try:
        parsed_date = date.fromisoformat(str(p['date']))
    except (TypeError, ValueError) as exc:
        raise ValueError('日照日期须为有效 YYYY-MM-DD') from exc
    p['date'] = parsed_date.isoformat()
    p['benchmark_year'] = parsed_date.year

    p['start_time_minutes'] = _parse_hhmm(p['start_time'], 'start_time')
    p['end_time_minutes'] = _parse_hhmm(p['end_time'], 'end_time')
    if p['end_time_minutes'] <= p['start_time_minutes']:
        raise ValueError('日照结束时间须晚于开始时间（单日有效带）')

    p['step_minutes'] = number(p['step_minutes'], '时间步长 step_minutes', 0, strict=True, maximum=1.0)
    p['minimum_continuous_minutes'] = number(
        p['minimum_continuous_minutes'], '最小连续日照段 minimum_continuous_minutes', 0, strict=True
    )
    if p['minimum_continuous_minutes'] < 5.0 - 1e-9:
        raise ValueError('按 GB/T 50947-2014 摘录口径，最小连续日照计入段不得小于 5.0 min')

    duration_minutes = p['end_time_minutes'] - p['start_time_minutes']
    bins = duration_minutes / p['step_minutes']
    if abs(bins - round(bins)) > 1e-8:
        raise ValueError('有效时段须能被时间步长整除')
    p['time_bin_count'] = int(round(bins))
    p['effective_window_hours'] = duration_minutes / 60.0

    p['required_hours'] = number(
        p['required_hours'], '有效日照阈值小时 required_hours', 0, strict=True, maximum=p['effective_window_hours']
    )
    p['required_minutes'] = round(p['required_hours'] * 60.0, 6)

    if not isinstance(p['old_city_1h_confirmed'], bool):
        raise ValueError('old_city_1h_confirmed 须为布尔值')
    if std_key == 'dahan' and p['required_hours'] < 3.0 - 1e-9 and not p['old_city_1h_confirmed']:
        raise ValueError(
            '大寒日阈值低于 3 h（如旧区改建 ≥1 h）不自动降标；'
            '须人工核对旧区认定与专项论证并显式确认 old_city_1h_confirmed=true。'
        )

    if not isinstance(p['allow_coarse_preview'], bool):
        raise ValueError('allow_coarse_preview 须为布尔值')
    max_spacing = 10.0 if p['allow_coarse_preview'] else 5.0
    p['grid_spacing_m'] = number(
        p['grid_spacing_m'], '场地采样间距 grid_spacing_m', 1.0, strict=False, maximum=max_spacing
    )
    p['precision_label'] = (
        '示意精度（粗网格 >5 m）' if p['grid_spacing_m'] > 5.0 else '场地常规采样（1–5 m，方案示意）'
    )

    p['sample_height_m'] = number(p['sample_height_m'], '计算基准高度 sample_height_m', 0.0, strict=False, maximum=50.0)

    if p['missing_neighbor_policy'] not in ('exclude', 'assume'):
        raise ValueError('缺失邻栋高度策略须为 exclude 或 assume')
    if p['missing_neighbor_policy'] == 'assume':
        p['assumed_neighbor_height_m'] = number(p['assumed_neighbor_height_m'], '假设邻栋高度 assumed_neighbor_height_m')

    if not isinstance(p['include_proposed'], bool):
        raise ValueError('include_proposed 须为布尔值')

    decl_deg, eot_min = solar_terms(p['date'])
    p['declination_degrees'] = float(decl_deg)
    p['equation_of_time_minutes'] = float(eot_min)
    p['solar_formula_source'] = SOURCE
    p['time_system'] = '真太阳时'
    p['beijing_start_minutes'] = float(true_to_beijing_minutes(p['start_time_minutes'], p['longitude'], p['date']))
    p['beijing_end_minutes'] = float(true_to_beijing_minutes(p['end_time_minutes'], p['longitude'], p['date']))
    p['longitude_difference_arcmin'] = round(abs(p['longitude'] - GZ_SKILL_LON) * 60.0, 3)
    p['latitude_difference_arcmin'] = round(abs(p['latitude'] - GZ_SKILL_LAT) * 60.0, 3)
    p['tolerance_note'] = '软件允许偏差 ±3 min 仅用于检测标定口径，不是降低阈值的宽限，且不代表自研工具已达标定精度。'
    p['use_note'] = std_cfg['use_note']
    p['disclaimer'] = SITE_DISCLAIMER
    p['draft_notice'] = DRAFT_NOTICE
    return p


def _clean_polygonal(geom):
    """过滤非面几何碎片，返回 Polygon / MultiPolygon 或 None。"""
    if geom is None or geom.is_empty:
        return None
    if not geom.is_valid:
        geom = geom.buffer(0)
    polys = [poly for poly in polygons(geom) if not poly.is_empty and poly.area > 1e-6]
    if not polys:
        return None
    merged = unary_union(polys)
    if merged.is_empty:
        return None
    if merged.geom_type in ('Polygon', 'MultiPolygon'):
        return merged
    only_polys = [poly for poly in polygons(merged) if not poly.is_empty and poly.area > 1e-6]
    if not only_polys:
        return None
    return only_polys[0] if len(only_polys) == 1 else MultiPolygon(only_polys)


def site_points_visible_minutes(
    points_xy: np.ndarray,
    sample_height_m: float,
    vectors: np.ndarray,
    obstacles: list[dict[str, Any]],
) -> np.ndarray:
    """场地点开敞可见性判定（无墙法线）：太阳高度角 > 0 且射线未被棱柱遮挡。

    复用 raycast.compile_obstacle 编译出的棱柱边与环向符号，与 raycast.visible_minutes
    采用一致的射线—棱柱入口相交判定，支持任意凹多边形、带洞多边形与多部件。
    不伪造南向外法线去假装建筑窗位。
    """
    pts = np.asarray(points_xy, dtype=float)
    if pts.ndim != 2 or pts.shape[1] != 2:
        raise ValueError('points_xy 须为 (N, 2) 数组')
    n_pts = len(pts)
    n_times = len(vectors)
    if n_pts == 0 or n_times == 0:
        return np.zeros((n_pts, n_times), dtype=bool)

    sun_up = vectors[:, 2] > 0.0
    visible = np.broadcast_to(sun_up[None, :], (n_pts, n_times)).copy()
    if not sun_up.any() or not obstacles:
        return visible

    horizontal = np.linalg.norm(vectors[:, :2], axis=1)
    direction = vectors[:, :2] / np.maximum(horizontal[:, None], 1e-15)
    tangent = vectors[:, 2] / np.maximum(horizontal, 1e-15)
    px = pts[:, 0]
    py = pts[:, 1]
    has_contains_xy = hasattr(shapely, 'contains_xy')

    for obstacle in obstacles:
        dh = float(obstacle['height']) - float(sample_height_m)
        if dh <= 0.0 or not visible.any():
            continue
        geom = obstacle['geometry']
        reach = dh / np.maximum(tangent, 1e-15)

        # 按该遮挡体在有效时段内可能投射的最大阴影包围盒粗筛候选点
        up_reach = reach[sun_up]
        dx_up = -direction[sun_up, 0] * up_reach
        dy_up = -direction[sun_up, 1] * up_reach
        ox0, oy0, ox1, oy1 = geom.bounds
        sminx = ox0 + min(0.0, float(np.min(dx_up)))
        smaxx = ox1 + max(0.0, float(np.max(dx_up)))
        sminy = oy0 + min(0.0, float(np.min(dy_up)))
        smaxy = oy1 + max(0.0, float(np.max(dy_up)))

        cand = np.flatnonzero(
            (px >= sminx - 1e-6)
            & (px <= smaxx + 1e-6)
            & (py >= sminy - 1e-6)
            & (py <= smaxy + 1e-6)
            & np.any(visible, axis=1)
        )
        if cand.size == 0:
            continue

        # 落入遮挡体轮廓内部的点直接全时段遮挡
        if has_contains_xy:
            inside = shapely.contains_xy(geom, px[cand], py[cand])
        else:
            pgeom = prep(geom)
            inside = np.array([pgeom.contains(Point(px[i], py[i])) for i in cand], dtype=bool)
        if np.any(inside):
            visible[cand[inside], :] = False
            cand = cand[~inside]
            if cand.size == 0:
                continue

        cand_pts = pts[cand]
        starts = obstacle['starts']
        edges = obstacle['edges']
        signs = obstacle['signs']

        for e_idx in range(len(edges)):
            a = starts[e_idx]
            edge = edges[e_idx]
            sign = signs[e_idx]

            # cross(d, edge) = d_x * edge_y - d_y * edge_x; enters = cross(edge, d) * sign > 1e-12
            denom = direction[:, 0] * edge[1] - direction[:, 1] * edge[0]
            enters = (-denom * sign) > 1e-12
            active_t = np.flatnonzero(sun_up & (np.abs(denom) > 1e-12) & enters)
            if active_t.size == 0:
                continue

            offset_x = a[0] - cand_pts[:, 0]
            offset_y = a[1] - cand_pts[:, 1]
            num_dist = offset_x * edge[1] - offset_y * edge[0]
            inv_denom = 1.0 / denom[active_t]

            dist = num_dist[:, None] * inv_denom[None, :]
            reach_t = reach[active_t]
            dist_ok = (dist >= 0.0) & (dist < reach_t[None, :] - 1e-8)
            if not np.any(dist_ok):
                continue

            d_act = direction[active_t]
            along = (
                offset_x[:, None] * d_act[None, :, 1] - offset_y[:, None] * d_act[None, :, 0]
            ) * inv_denom[None, :]
            hits = dist_ok & (along >= -1e-10) & (along <= 1.0 + 1e-10)
            if np.any(hits):
                visible[np.ix_(cand, active_t)] &= ~hits

    return visible


def extract_p1_neighbor_obstacles(
    site_input: dict[str, Any],
    params: dict[str, Any],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], list[dict[str, Any]]]:
    """从 P1 site_input.json 提取邻栋遮挡体，严格按 missing_neighbor_policy 披露缺高邻栋。"""
    obstacles: list[dict[str, Any]] = []
    included_records: list[dict[str, Any]] = []
    excluded_records: list[dict[str, Any]] = []

    for idx, n in enumerate(site_input.get('neighbors') or []):
        identifier = str(n.get('src_handle') or f'N{idx + 1}')
        geom_raw = n.get('geom')
        if not geom_raw:
            excluded_records.append({
                'neighbor_id': identifier,
                'height_status': 'missing_geometry',
                'reason': '周边未纳入：邻栋几何缺失',
            })
            continue
        geom = _clean_polygonal(shape(geom_raw))
        if geom is None:
            excluded_records.append({
                'neighbor_id': identifier,
                'height_status': 'invalid_geometry',
                'reason': '周边未纳入：邻栋几何无效或空多边形',
            })
            continue

        status = str(n.get('height_status') or 'unknown')
        source = str(n.get('height_source') or '')
        raw_h = n.get('height_for_spacing_m')
        if raw_h is None:
            raw_h = n.get('height_m')

        is_unknown = (
            status == 'unknown'
            or source == 'band_upper_bound'
            or raw_h is None
            or not (isinstance(raw_h, (int, float)) and math.isfinite(float(raw_h)) and float(raw_h) > 0)
        )

        if is_unknown:
            if params['missing_neighbor_policy'] == 'assume':
                height_m = float(params['assumed_neighbor_height_m'])
                eff_status = 'assumed'
                eff_source = '高度缺失，使用显式 assumed_neighbor_height_m 假设'
            else:
                excluded_records.append({
                    'neighbor_id': identifier,
                    'height_status': 'unknown',
                    'height_source': source or 'unknown',
                    'reason': '周边未纳入：邻栋高度缺失（P1 退距按高度档上限保守取值，日照不静默补数）',
                })
                continue
        else:
            height_m = float(raw_h)
            eff_status = status
            eff_source = source or ('known' if status == 'known' else 'inferred')

        obstacles.append(compile_obstacle(geom, height_m, identifier))
        included_records.append({
            'neighbor_id': identifier,
            'height_m': round(height_m, 3),
            'height_status': eff_status,
            'height_source': eff_source,
            'height_note': str(n.get('height_note') or ''),
            'use': n.get('use'),
            'area_m2': round(float(geom.area), 2),
        })

    return obstacles, included_records, excluded_records


def _compile_proposed_obstacles(
    proposed_buildings: list[dict[str, Any]] | None,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    obstacles: list[dict[str, Any]] = []
    records: list[dict[str, Any]] = []
    for idx, item in enumerate(proposed_buildings or []):
        if not isinstance(item, dict):
            continue
        geom_raw = item.get('geometry') or item.get('geom')
        if not geom_raw:
            continue
        geom = _clean_polygonal(shape(geom_raw) if isinstance(geom_raw, dict) else geom_raw)
        if geom is None:
            continue
        bldg_id = str(item.get('id') or item.get('bldg_id') or f'PROPOSED_{idx + 1}')
        raw_h = item.get('total_height_m', item.get('height_m'))
        if raw_h is None:
            continue
        h = number(raw_h, f'方案体块 {bldg_id} 高度')
        obstacles.append(compile_obstacle(geom, h, bldg_id))
        records.append({
            'bldg_id': bldg_id,
            'height_m': round(h, 3),
            'area_m2': round(float(geom.area), 2),
            'source': str(item.get('source') or '已载入方案体块'),
        })
    return obstacles, records


def _largest_component_bbox(geom) -> list[float] | None:
    if geom is None or geom.is_empty:
        return None
    polys = [poly for poly in polygons(geom) if not poly.is_empty and poly.area > 1e-6]
    if not polys:
        return None
    biggest = max(polys, key=lambda p: p.area)
    minx, miny, maxx, maxy = biggest.bounds
    return [round(maxx - minx, 2), round(maxy - miny, 2)]


def run_site_sunlight(
    buildable_geometry,
    obstacles: list[dict[str, Any]],
    params: dict[str, Any] | None = None,
    *,
    site_redline_geometry=None,
    neighbor_records: list[dict[str, Any]] | None = None,
    excluded_neighbors: list[dict[str, Any]] | None = None,
    proposed_buildings: list[dict[str, Any]] | None = None,
    scenario: dict[str, Any] | None = None,
    project_name: str | None = None,
) -> dict[str, Any]:
    """在可建范围（退距 ∩ 退界）上计算场地日照有效时数色带与有日照净可建多边形。

    Parameters
    ----------
    buildable_geometry : shapely Geometry or GeoJSON dict
        P1 用地条件算出的可建范围（退距 ∩ 退界）。
    obstacles : list of compiled obstacle dicts
        由 raycast.compile_obstacle 编译的周边现状遮挡体列表。
    params : dict, optional
        日照计算参数（经 validate_site_params 校验）。
    """
    started = time.perf_counter()
    p = validate_site_params(params)

    buildable = _clean_polygonal(
        shape(buildable_geometry) if isinstance(buildable_geometry, dict) else buildable_geometry
    )
    if buildable is None or buildable.area <= 1e-6:
        raise ValueError('当前场景可建范围为空，无法计算场地日照')

    site_redline = None
    if site_redline_geometry is not None:
        site_redline = _clean_polygonal(
            shape(site_redline_geometry) if isinstance(site_redline_geometry, dict) else site_redline_geometry
        )

    all_obstacles = list(obstacles or [])
    proposed_records: list[dict[str, Any]] = []
    if p['include_proposed'] and proposed_buildings:
        prop_obs, proposed_records = _compile_proposed_obstacles(proposed_buildings)
        all_obstacles.extend(prop_obs)

    # 1. 生成覆盖 buildable 的规则采样网格（每格覆盖格心或交集代表点，无边界漏格）
    spacing = float(p['grid_spacing_m'])
    minx, miny, maxx, maxy = buildable.bounds
    cols = max(1, int(math.ceil((maxx - minx) / spacing)))
    rows = max(1, int(math.ceil((maxy - miny) / spacing)))

    # 超大地块保护：仅在点数 > 12000 且未显式指定小步距时放宽到 5 m 并标注
    auto_adjusted_spacing = False
    if cols * rows > 12000 and spacing < 5.0:
        spacing = min(5.0, max(spacing, math.sqrt((maxx - minx) * (maxy - miny) / 8000.0)))
        spacing = round(spacing, 2)
        cols = max(1, int(math.ceil((maxx - minx) / spacing)))
        rows = max(1, int(math.ceil((maxy - miny) / spacing)))
        p['grid_spacing_m'] = spacing
        auto_adjusted_spacing = True

    prep_buildable = prep(buildable)
    cell_coords: list[tuple[int, int]] = []
    cell_boxes: list[Polygon] = []
    sample_pts: list[tuple[float, float]] = []

    for r in range(rows):
        y0 = miny + r * spacing
        y1 = y0 + spacing
        cy = y0 + 0.5 * spacing
        for c in range(cols):
            x0 = minx + c * spacing
            x1 = x0 + spacing
            cbox = box(x0, y0, x1, y1)
            if not prep_buildable.intersects(cbox):
                continue
            cx = x0 + 0.5 * spacing
            if prep_buildable.contains(Point(cx, cy)):
                pt_xy = (cx, cy)
            else:
                inter = cbox.intersection(buildable)
                if inter.is_empty or inter.area <= 1e-8:
                    continue
                rep = inter.representative_point()
                pt_xy = (float(rep.x), float(rep.y))
            cell_coords.append((c, r))
            cell_boxes.append(cbox)
            sample_pts.append(pt_xy)

    if not sample_pts:
        # 极窄细长条回退单代表点
        rep = buildable.representative_point()
        cell_coords = [(0, 0)]
        cell_boxes = [box(minx, miny, maxx, maxy)]
        sample_pts = [(float(rep.x), float(rep.y))]

    # 2. 复用 qiangpai.sunlight.solar.sun_vectors 计算真太阳时太阳方向向量
    times = p['start_time_minutes'] + (np.arange(p['time_bin_count']) + 0.5) * p['step_minutes']
    vectors = sun_vectors(p['date'], p['latitude'], times, p['north_angle_deg'])

    # 3. 逐分钟开敞点射线求遮挡 + 复用 raycast.qualifying_intervals 累计 ≥5 min 连续段
    vis_matrix = site_points_visible_minutes(
        np.asarray(sample_pts, dtype=float),
        p['sample_height_m'],
        vectors,
        all_obstacles,
    )

    minutes_arr = np.empty(len(sample_pts), dtype=float)
    raw_minutes_arr = np.count_nonzero(vis_matrix, axis=1) * float(p['step_minutes'])
    for i in range(len(sample_pts)):
        eff_min, _ = qualifying_intervals(
            vis_matrix[i],
            start_minute=p['start_time_minutes'],
            step_minutes=p['step_minutes'],
            minimum_minutes=p['minimum_continuous_minutes'],
        )
        minutes_arr[i] = eff_min

    hours_arr = minutes_arr / 60.0
    req_min = float(p['required_minutes'])
    qualifying_mask = minutes_arr >= (req_min - 1e-9)

    # 4. 构造色带多边形（0..8h）与「有日照净可建」多边形，均裁剪到 buildable 内
    band_cells: dict[int, list[Polygon]] = {b: [] for b in range(len(COLOR_RAMP))}
    grid_cells_compact: list[list[Any]] = []
    qualifying_boxes: list[Polygon] = []

    for i, ((c, r), cbox) in enumerate(zip(cell_coords, cell_boxes)):
        hrs = float(hours_arr[i])
        b_idx = min(len(COLOR_RAMP) - 1, max(0, int(math.floor(hrs + 1e-9))))
        band_cells[b_idx].append(cbox)
        grid_cells_compact.append([c, r, round(float(minutes_arr[i]), 1)])
        if qualifying_mask[i]:
            qualifying_boxes.append(cbox)

    band_features: list[dict[str, Any]] = []
    for b_idx in range(len(COLOR_RAMP)):
        boxes_b = band_cells[b_idx]
        if not boxes_b:
            continue
        clipped = _clean_polygonal(unary_union(boxes_b).intersection(buildable))
        if clipped is None:
            continue
        rgba = COLOR_RAMP[b_idx]
        band_features.append({
            'type': 'Feature',
            'geometry': mapping(clipped),
            'properties': {
                'kind': 'sun_band',
                'band_index': b_idx,
                'label': BAND_LABELS[b_idx],
                'min_hours': b_idx,
                'max_hours': b_idx + 1 if b_idx < 8 else None,
                'area_m2': round(float(clipped.area), 2),
                'color_rgba': rgba,
                'color_css': f'rgba({rgba[0]},{rgba[1]},{rgba[2]},{rgba[3] / 255.0:.2f})',
                'disclaimer': SITE_DISCLAIMER,
            },
        })

    net_geom = _clean_polygonal(unary_union(qualifying_boxes).intersection(buildable)) if qualifying_boxes else None
    buildable_area = float(buildable.area)
    net_area = float(net_geom.area) if net_geom is not None else 0.0
    net_area = min(net_area, buildable_area)
    shaded_area = max(0.0, buildable_area - net_area)
    net_ratio = (net_area / buildable_area) if buildable_area > 0 else 0.0

    # 5. 汇总邻栋台账、缺项清单与假设说明
    inc_neighbors = list(neighbor_records or [])
    exc_neighbors = list(excluded_neighbors or [])
    known_cnt = sum(1 for r in inc_neighbors if r.get('height_status') == 'known')
    inferred_cnt = sum(1 for r in inc_neighbors if r.get('height_status') == 'inferred')
    assumed_cnt = sum(1 for r in inc_neighbors if r.get('height_status') == 'assumed')

    missing_items: list[dict[str, Any]] = []
    if exc_neighbors:
        sample_ids = [str(r.get('neighbor_id')) for r in exc_neighbors[:12]]
        suffix = f' 等共 {len(exc_neighbors)} 栋' if len(exc_neighbors) > 12 else f'（共 {len(exc_neighbors)} 栋）'
        missing_items.append({
            'code': 'EXCLUDED_UNKNOWN_NEIGHBOR_HEIGHTS',
            'level': 'WARN',
            'count': len(exc_neighbors),
            'handles': [str(r.get('neighbor_id')) for r in exc_neighbors],
            'detail': f'已排除 {len(exc_neighbors)} 栋缺失高度邻栋（不静默补数）：{"、".join(sample_ids)}{suffix}；实际遮挡可能严于当前示意结果。',
        })
    if inferred_cnt > 0:
        missing_items.append({
            'code': 'INFERRED_NEIGHBOR_HEIGHTS',
            'level': 'INFO',
            'count': inferred_cnt,
            'detail': f'有 {inferred_cnt} 栋参与遮挡邻栋的高度为由图纸层数/屋面推算（如层数×3m+1.5m），未测绘核实。',
        })
    if assumed_cnt > 0:
        missing_items.append({
            'code': 'ASSUMED_NEIGHBOR_HEIGHTS',
            'level': 'WARN',
            'count': assumed_cnt,
            'detail': f'有 {assumed_cnt} 栋缺高邻栋使用了显式假设高度 {p["assumed_neighbor_height_m"]} m，非实测值。',
        })
    if p['include_proposed'] and not proposed_records:
        missing_items.append({
            'code': 'NO_PROPOSED_MASSING',
            'level': 'INFO',
            'count': 0,
            'detail': '已勾选纳入方案体块，但当前项目尚未载入方案体块，本次仅按周边现状建筑计算场地本底日照。',
        })
    missing_items.append({
        'code': 'NO_WINDOW_OR_ROOM_MODEL',
        'level': 'INFO',
        'detail': '当前为场地平面网格示意（开敞点规则），无逐户房间/窗位/阳台/女儿墙与地形高差资料，不能替代住宅满窗合规或周边现状建前建后日照影响复核。',
    })
    missing_items.append({
        'code': 'UNCALIBRATED_TOOL_AND_DRAFT_PACK',
        'level': 'INFO',
        'detail': f'{SITE_DISCLAIMER} {DRAFT_NOTICE}',
    })
    if max(p['longitude_difference_arcmin'], p['latitude_difference_arcmin']) > 15.0:
        missing_items.append({
            'code': 'COORDINATE_OFFSET_EXCEEDS_15_ARCMIN',
            'level': 'WARN',
            'detail': (
                f'当前坐标相对广州示例代表点（E113°14′/N23°08′）经差 {p["longitude_difference_arcmin"]:.2f}′、'
                f'纬差 {p["latitude_difference_arcmin"]:.2f}′（>15′），请核对项目实际经纬度与地方规范包。'
            ),
        })

    assumptions = [
        f'规范包：国标（GB 55038 / GB 50180-2018 / GB/T 50947-2014 摘录）+ 广州地方示例包（送审稿/征求意见稿，非已生效文本）。',
        f'太阳位置：复用 qiangpai.sunlight.solar（NOAA 谐波近似，{p["date"]}，赤纬 {p["declination_degrees"]:.4f}°，EoT {p["equation_of_time_minutes"]:.4f} min，几何太阳圆心无大气折射）。',
        f'时间口径：真太阳时 {p["start_time"]}–{p["end_time"]}，步长 {p["step_minutes"]:g} min（共 {p["time_bin_count"]} 片，半开时间片中点采样），最小连续日照段 ≥{p["minimum_continuous_minutes"]:g} min；±3 min 软件允许偏差未作阈值宽限。',
        f'场地点规则：无墙外法线（不伪造南窗法线）；太阳高度角 >0° 且射线在基准高度 +{p["sample_height_m"]:g} m 处不被棱柱遮挡即计入受照。',
        f'采样网格：间距 {p["grid_spacing_m"]:g} m（共 {len(sample_pts)} 采样点，{"因地块较大自动放宽至 ≤5 m" if auto_adjusted_spacing else "符合场地采样 1–5 m 建议"}）；有日照净可建 = 达标格并集 ∩ P1 可建范围。',
        f'遮挡范围：纳入周边现状 {len(inc_neighbors)} 栋（实测/显式 {known_cnt} 栋、推算 {inferred_cnt} 栋、假设 {assumed_cnt} 栋），缺高排除 {len(exc_neighbors)} 栋；纳入方案体块 {len(proposed_records)} 栋。',
        SITE_DISCLAIMER,
    ]
    if p['standard'] == 'dahan' and p['required_hours'] < 3.0 - 1e-9:
        assumptions.append(
            f'人工手动降标确认：当前采用大寒日 ≥{p["required_hours"]:g} h（已确认 old_city_1h_confirmed=true），仅适用于符合旧区认定范围并经专项论证的项目。'
        )

    kpi = {
        'buildable_area_m2': round(buildable_area, 2),
        'net_buildable_area_m2': round(net_area, 2),
        'shaded_area_m2': round(shaded_area, 2),
        'net_ratio': round(net_ratio, 4),
        'net_ratio_pct': round(net_ratio * 100.0, 1),
        'net_bbox_m': _largest_component_bbox(net_geom),
        'min_hours': round(float(np.min(hours_arr)), 2),
        'median_hours': round(float(np.median(hours_arr)), 2),
        'mean_hours': round(float(np.mean(hours_arr)), 2),
        'max_hours': round(float(np.max(hours_arr)), 2),
        'raw_median_hours': round(float(np.median(raw_minutes_arr)) / 60.0, 2),
        'sample_count': len(sample_pts),
        'qualifying_sample_count': int(np.count_nonzero(qualifying_mask)),
        'qualifying_sample_ratio': round(float(np.count_nonzero(qualifying_mask)) / len(sample_pts), 4),
        'included_neighbor_count': len(inc_neighbors),
        'known_neighbor_count': known_cnt,
        'inferred_neighbor_count': inferred_cnt,
        'assumed_neighbor_count': assumed_cnt,
        'excluded_neighbor_count': len(exc_neighbors),
        'proposed_obstacle_count': len(proposed_records),
    }

    net_feature = None
    if net_geom is not None:
        net_feature = {
            'type': 'Feature',
            'geometry': mapping(net_geom),
            'properties': {
                'kind': 'sun_net_buildable',
                'standard': p['standard'],
                'standard_name': p['standard_name'],
                'required_hours': p['required_hours'],
                'required_minutes': p['required_minutes'],
                'area_m2': round(net_area, 2),
                'net_ratio_pct': round(net_ratio * 100.0, 1),
                'disclaimer': SITE_DISCLAIMER,
            },
        }

    buildable_feature = {
        'type': 'Feature',
        'geometry': mapping(buildable),
        'properties': {
            'kind': 'buildable_by_form',
            'area_m2': round(buildable_area, 2),
            'disclaimer': SITE_DISCLAIMER,
        },
    }

    redline_feature = None
    if site_redline is not None:
        redline_feature = {
            'type': 'Feature',
            'geometry': mapping(site_redline),
            'properties': {
                'kind': 'site_redline',
                'area_m2': round(float(site_redline.area), 2),
                'disclaimer': SITE_DISCLAIMER,
            },
        }

    return {
        'status': 'completed',
        'project_name': project_name,
        'scenario': scenario,
        'disclaimer': SITE_DISCLAIMER,
        'draft_notice': DRAFT_NOTICE,
        'params': p,
        'kpi': kpi,
        'net_buildable': net_feature,
        'buildable': buildable_feature,
        'site_redline': redline_feature,
        'bands': {
            'type': 'FeatureCollection',
            'disclaimer': SITE_DISCLAIMER,
            'features': band_features,
        },
        'grid': {
            'origin_x': round(minx, 4),
            'origin_y': round(miny, 4),
            'spacing_m': spacing,
            'cols': cols,
            'rows': rows,
            'unit': 'minutes',
            'cells': grid_cells_compact,
        },
        'color_ramp': [
            {
                'band_index': idx,
                'label': BAND_LABELS[idx],
                'rgba': rgba,
                'css': f'rgba({rgba[0]},{rgba[1]},{rgba[2]},{rgba[3] / 255.0:.2f})',
            }
            for idx, rgba in enumerate(COLOR_RAMP)
        ],
        'obstacles': {
            'included': inc_neighbors,
            'excluded': exc_neighbors,
            'proposed': proposed_records,
        },
        'missing_items': missing_items,
        'assumptions': assumptions,
        'proposed_window_check': None,
        'software': {
            'engine': 'qiangpai.sunlight.site_grid',
            'solar_core': 'qiangpai.sunlight.solar',
            'raycast_core': 'qiangpai.sunlight.raycast',
            'python': platform.python_version(),
            'numpy': np.__version__,
            'shapely': shapely.__version__,
            'calibrated': False,
        },
        'elapsed_seconds': round(time.perf_counter() - started, 3),
    }


def run_site_sunlight_from_p1_dir(
    out_dir: str | Path,
    params: dict[str, Any] | None = None,
    *,
    scenario: dict[str, Any] | str | None = None,
    proposed_buildings: list[dict[str, Any]] | None = None,
    settings: dict[str, Any] | None = None,
) -> dict[str, Any]:
    """从 P1 输出目录（site_input.json + site_conditions_oriented.geojson）执行场地日照分析。"""
    out = Path(out_dir)
    site_path = out / 'site_input.json'
    cond_path = out / 'site_conditions_oriented.geojson'
    if not site_path.is_file() or not cond_path.is_file():
        raise FileNotFoundError('请先完成用地条件（P1）分析，再计算场地日照')

    site_input = read_json(site_path)
    cond_fc = read_json(cond_path)

    # 解析目标场景
    scen_band = scen_orient = scen_form = None
    if isinstance(scenario, str) and scenario.strip():
        parts = [s.strip() for s in scenario.split('|')]
        scen_band = parts[0] if len(parts) >= 1 and parts[0] else None
        scen_orient = parts[1] if len(parts) >= 2 and parts[1] else None
        scen_form = parts[2] if len(parts) >= 3 and parts[2] else None
    elif isinstance(scenario, dict):
        scen_band = scenario.get('h_band') or scenario.get('band')
        scen_orient = scenario.get('orientation') or scenario.get('axis')
        scen_form = scenario.get('form')

    buildables = [
        f for f in (cond_fc.get('features') or [])
        if (f.get('properties') or {}).get('kind') == 'buildable_by_form'
    ]
    if not buildables:
        raise ValueError('当前 P1 结果中未找到可建范围（buildable_by_form），无法计算场地日照')

    chosen = None
    if scen_band or scen_orient or scen_form:
        for f in buildables:
            fp = f.get('properties') or {}
            if scen_band and str(fp.get('h_band', '')).upper() != str(scen_band).upper():
                continue
            if scen_orient and str(fp.get('orientation', '')) != str(scen_orient):
                continue
            if scen_form and str(fp.get('form', '')) != str(scen_form):
                continue
            chosen = f
            break
    if chosen is None:
        chosen = buildables[0]

    cp = chosen.get('properties') or {}
    resolved_scenario = {
        'h_band': cp.get('h_band'),
        'orientation': cp.get('orientation'),
        'form': cp.get('form'),
    }

    merged_params = dict(params or {})
    if 'north_angle_deg' not in merged_params or merged_params['north_angle_deg'] is None:
        merged_params['north_angle_deg'] = float(site_input.get('north_angle_deg') or 0.0)

    validated = validate_site_params(merged_params)
    obstacles, included_records, excluded_records = extract_p1_neighbor_obstacles(site_input, validated)

    # 若要求纳入方案体块且未显式传入，尝试从项目目录读取已载入的 massing.geojson
    eff_proposed = list(proposed_buildings or [])
    discovered_massing_path: Path | None = None
    if validated['include_proposed'] and not eff_proposed:
        for cand_path in (
            out / 'massing.geojson',
            out / 'massing' / 'massing.geojson',
            out.parent / 'massing' / 'massing.geojson',
        ):
            if cand_path.is_file():
                discovered_massing_path = cand_path
                try:
                    mdata = read_json(cand_path)
                    for feat in mdata.get('features') or []:
                        fp = feat.get('properties') or {}
                        if fp.get('layer') == 'QP_BLDG':
                            eff_proposed.append({
                                'id': fp.get('bldg_id'),
                                'geometry': feat.get('geometry'),
                                'height_m': fp.get('total_height_m', fp.get('height_m')),
                                'source': f'已载入方案（{cand_path.name}）',
                            })
                except Exception:
                    pass
                break

    site_redline_geom = (site_input.get('site_redline') or {}).get('geom')
    proj_name = (settings or {}).get('project_name') or site_input.get('project_name')

    result = run_site_sunlight(
        chosen['geometry'],
        obstacles,
        merged_params,
        site_redline_geometry=site_redline_geom,
        neighbor_records=included_records,
        excluded_neighbors=excluded_records,
        proposed_buildings=eff_proposed,
        scenario=resolved_scenario,
        project_name=proj_name,
    )

    # 若发现含逐户 QP_UNIT 窗位的方案 GeoJSON，可选调用既有 run_sunlight 附带户/窗示意
    if discovered_massing_path is not None and validated['include_proposed']:
        try:
            mdata = read_json(discovered_massing_path)
            has_units = any((f.get('properties') or {}).get('layer') == 'QP_UNIT' for f in mdata.get('features') or [])
            if has_units:
                from .service import run_sunlight
                win_params = {
                    'longitude': validated['longitude'],
                    'latitude': validated['latitude'],
                    'date': validated['date'],
                    'start_time': validated['start_time'],
                    'end_time': validated['end_time'],
                    'step_minutes': validated['step_minutes'],
                    'minimum_continuous_minutes': validated['minimum_continuous_minutes'],
                    'required_minutes': validated['required_minutes'],
                    'missing_neighbor_policy': validated['missing_neighbor_policy'],
                }
                if validated['missing_neighbor_policy'] == 'assume':
                    win_params['assumed_neighbor_height_m'] = validated['assumed_neighbor_height_m']
                win_res = run_sunlight(discovered_massing_path, win_params, out_dir=out / 'sunlight_window_check')
                metrics = win_res.get('metrics') or {}
                result['proposed_window_check'] = {
                    'status': 'completed',
                    'source': discovered_massing_path.name,
                    'sampled_units': metrics.get('sampled_units'),
                    'total_units': metrics.get('total_units'),
                    'failed_units': metrics.get('failed_units'),
                    'failed_buildings': metrics.get('failed_buildings'),
                    'scope': '假设窗示意，非满窗/逐户正式合规结论',
                    'disclaimer': SITE_DISCLAIMER,
                }
        except Exception as exc:
            result['proposed_window_check'] = {
                'status': 'skipped',
                'reason': f'未执行逐户假设窗示意（缺完整窗位/户资料）：{exc}',
                'disclaimer': SITE_DISCLAIMER,
            }

    return result
