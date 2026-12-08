"""按边退距生成分高度可建面（Shapely）。

策略（gis_phase1.md 模式 B）：
- 外环规范为 CCW；每边按 d_i 做内侧平行线；顶点用相邻平行线求交（miter，mitre_limit）。
- 结果与原多边形求交并 make_valid。半平面裁剪仅作凸包兼容/回退，凹地块禁止用无限半平面。
"""

from __future__ import annotations

from typing import Optional

from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

from .schemas import (
    BuildableEnvelope,
    EdgeSetback,
    HeightBand,
    OrientationRole,
    RoadEdge,
    SiteInput,
    SiteParams,
    UseType,
)
from . import setback_rules as rules


def _ring(coords: list[tuple[float, float]]) -> list[tuple[float, float]]:
    if not coords:
        return coords
    if coords[0] != coords[-1]:
        return list(coords) + [coords[0]]
    return list(coords)


def _edge_segments(ring: list[tuple[float, float]]) -> list[tuple[tuple[float, float], tuple[float, float]]]:
    """闭合环 → 边列表（不含重复闭合点作为起点重复）。"""
    pts = ring[:-1] if ring[0] == ring[-1] else list(ring)
    n = len(pts)
    return [(pts[i], pts[(i + 1) % n]) for i in range(n)]


def _inward_normal(p0: tuple[float, float], p1: tuple[float, float], poly: Polygon) -> tuple[float, float]:
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    length = (dx * dx + dy * dy) ** 0.5
    if length < 1e-12:
        return (0.0, 0.0)
    # 左侧法向（外环逆时针 → 指向内侧）
    nx, ny = -dy / length, dx / length
    mx, my = (p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0
    test = Point(mx + nx * 0.01, my + ny * 0.01)
    if not poly.contains(test) and not poly.covers(test):
        nx, ny = -nx, -ny
    return (nx, ny)


def _match_road(
    p0: tuple[float, float],
    p1: tuple[float, float],
    roads: list[RoadEdge],
    tol: float = 2.0,
) -> Optional[RoadEdge]:
    """边中点靠近某条 road LineString 则视为临路边。"""
    mid = Point((p0[0] + p1[0]) / 2.0, (p0[1] + p1[1]) / 2.0)
    best: Optional[RoadEdge] = None
    best_d = tol
    for r in roads:
        if not r.touches_boundary or len(r.coords) < 2:
            continue
        ls = LineString(r.coords)
        d = ls.distance(mid)
        if d < best_d:
            best_d = d
            best = r
    return best


def _halfplane_cut(poly: Polygon, p0: tuple[float, float], p1: tuple[float, float], dist: float, reference: Polygon | None = None) -> Polygon:
    """沿边内缩 dist：用足够大的矩形半平面裁剪（仅凸形可靠；凹形会过切）。"""
    if dist <= 0:
        return poly
    nx, ny = _inward_normal(p0, p1, reference if reference is not None else poly)
    if nx == 0.0 and ny == 0.0:
        return poly
    q0 = (p0[0] + nx * dist, p0[1] + ny * dist)
    q1 = (p1[0] + nx * dist, p1[1] + ny * dist)
    dx, dy = p1[0] - p0[0], p1[1] - p0[1]
    length = (dx * dx + dy * dy) ** 0.5
    tx, ty = dx / length, dy / length
    big = max(poly.bounds[2] - poly.bounds[0], poly.bounds[3] - poly.bounds[1], 1.0) * 10.0
    a = (q0[0] - tx * big, q0[1] - ty * big)
    b = (q1[0] + tx * big, q1[1] + ty * big)
    c = (b[0] + nx * big, b[1] + ny * big)
    d = (a[0] + nx * big, a[1] + ny * big)
    hp = Polygon([a, b, c, d])
    out = poly.intersection(hp)
    if out.is_empty:
        return Polygon()
    if out.geom_type == "Polygon":
        return out
    if out.geom_type == "MultiPolygon":
        return max(out.geoms, key=lambda g: g.area)
    return Polygon()


def _line_intersection(
    a0: tuple[float, float],
    a1: tuple[float, float],
    b0: tuple[float, float],
    b1: tuple[float, float],
) -> tuple[float, float] | None:
    x1, y1 = a0
    x2, y2 = a1
    x3, y3 = b0
    x4, y4 = b1
    den = (x1 - x2) * (y3 - y4) - (y1 - y2) * (x3 - x4)
    if abs(den) < 1e-14:
        return None
    t = ((x1 - x3) * (y3 - y4) - (y1 - y3) * (x3 - x4)) / den
    return (x1 + t * (x2 - x1), y1 + t * (y2 - y1))


def _orient_ccw_with_distances(
    poly: Polygon, edge_distances: list[float]
) -> tuple[Polygon, list[float]]:
    """外环改为 CCW，并重排边距使边 i 仍对应同一条几何边。"""
    if poly.exterior.is_ccw:
        return poly, list(edge_distances)
    coords = list(poly.exterior.coords)[:-1]
    n = len(coords)
    if len(edge_distances) != n:
        raise ValueError(f"边数 {n} 与退距数 {len(edge_distances)} 不一致")
    coords_ccw = list(reversed(coords))
    # 反转开环后：新边 i 对应旧边 (n-2-i) % n
    dists_ccw = [edge_distances[(n - 2 - i) % n] for i in range(n)]
    return Polygon(coords_ccw + [coords_ccw[0]]), dists_ccw


def _offset_miter_stitch(
    poly: Polygon,
    edge_distances: list[float],
    *,
    mitre_limit: float = 2.0,
) -> Polygon:
    """模式 B：逐边内侧平行线 + 顶点 miter 求交拼环。"""
    import math
    from shapely import make_valid

    poly_ccw, dists = _orient_ccw_with_distances(poly, edge_distances)
    coords = list(poly_ccw.exterior.coords)[:-1]
    n = len(coords)
    lines: list[tuple[tuple[float, float], tuple[float, float]]] = []
    for i in range(n):
        p0, p1 = coords[i], coords[(i + 1) % n]
        dx, dy = p1[0] - p0[0], p1[1] - p0[1]
        length = math.hypot(dx, dy)
        if length < 1e-12:
            lines.append((p0, p1))
            continue
        # CCW 左法向 = 内侧
        nx, ny = -dy / length, dx / length
        d = dists[i]
        lines.append(((p0[0] + nx * d, p0[1] + ny * d), (p1[0] + nx * d, p1[1] + ny * d)))

    new_pts: list[tuple[float, float]] = []
    for i in range(n):
        L0 = lines[(i - 1) % n]
        L1 = lines[i]
        ipt = _line_intersection(L0[0], L0[1], L1[0], L1[1])
        if ipt is None:
            ipt = L1[0]
        else:
            vx, vy = coords[i]
            spike = math.hypot(ipt[0] - vx, ipt[1] - vy)
            d_ref = max(dists[(i - 1) % n], dists[i], 1e-9)
            if spike > mitre_limit * d_ref:
                # 尖刺过长：退回两法向平均位移（近似 bevel）
                p_prev, p_cur = coords[(i - 1) % n], coords[i]
                p_next = coords[(i + 1) % n]
                dx0, dy0 = p_cur[0] - p_prev[0], p_cur[1] - p_prev[1]
                l0 = math.hypot(dx0, dy0) or 1.0
                dx1, dy1 = p_next[0] - p_cur[0], p_next[1] - p_cur[1]
                l1 = math.hypot(dx1, dy1) or 1.0
                nx0, ny0 = -dy0 / l0, dx0 / l0
                nx1, ny1 = -dy1 / l1, dx1 / l1
                ipt = (
                    vx + (nx0 * dists[(i - 1) % n] + nx1 * dists[i]) / 2.0,
                    vy + (ny0 * dists[(i - 1) % n] + ny1 * dists[i]) / 2.0,
                )
        new_pts.append(ipt)

    result = make_valid(Polygon(new_pts))
    if result.is_empty:
        return Polygon()
    if result.geom_type == "MultiPolygon":
        result = max(result.geoms, key=lambda g: g.area)
    clipped = result.intersection(poly_ccw)
    if clipped.is_empty:
        return Polygon()
    if clipped.geom_type == "Polygon":
        return clipped
    if clipped.geom_type == "MultiPolygon":
        return max(clipped.geoms, key=lambda g: g.area)
    if clipped.geom_type == "GeometryCollection":
        polys = [g for g in clipped.geoms if g.geom_type == "Polygon" and not g.is_empty]
        return max(polys, key=lambda g: g.area) if polys else Polygon()
    return Polygon()


def offset_polygon_by_edge_distances(
    poly: Polygon,
    edge_distances: list[float],
    *,
    join_style: str = "miter",
    mitre_limit: float = 2.0,
) -> tuple[Polygon, list[str]]:
    """按边距内缩 — gis_phase1 模式 B（逐边 parallel + miter 拼环）。

    凹地块禁止无限半平面：半平面会切穿 L 形缺口对侧。
    失败时回退统一 max 负向 buffer 并告警。
    """
    import math

    if not poly.is_valid or poly.is_empty or poly.interiors:
        raise ValueError("需要无洞的有效 Polygon")
    if any(not math.isfinite(d) or d < 0 for d in edge_distances):
        raise ValueError("退距须为非负有限值")
    warnings: list[str] = []
    ring = list(poly.exterior.coords)
    segs = _edge_segments(ring)
    if len(edge_distances) != len(segs):
        raise ValueError(f"边数 {len(segs)} 与退距数 {len(edge_distances)} 不一致")

    # Every edge is at least dmin inward. A vanished uniform erosion cannot
    # reappear as a reflected miter ring after opposite offset lines cross.
    dmin = min(edge_distances) if edge_distances else 0.0
    if dmin > 0 and poly.buffer(-dmin).is_empty:
        return Polygon(), warnings

    concave = not poly.equals(poly.convex_hull)
    if concave:
        warnings.append(
            f"geometry_mode=B_per_edge_miter; join_style={join_style}; "
            f"mitre_limit={mitre_limit}; concave={concave}"
        )

    result = _offset_miter_stitch(poly, edge_distances, mitre_limit=mitre_limit)

    dmax = max(edge_distances) if edge_distances else 0.0
    fallback = False
    if result.is_empty and dmax > 0:
        fallback = True
    elif (not result.is_empty) and dmax > 0 and result.area < poly.area * 0.02:
        fallback = True

    if fallback:
        warnings.append(
            f"逐边 miter 结果不可用/过小，回退统一 max 退距 {dmax}m 负向 buffer"
        )
        buffered = poly.buffer(-dmax)
        if buffered.is_empty:
            return Polygon(), warnings
        if buffered.geom_type == "MultiPolygon":
            buffered = max(buffered.geoms, key=lambda g: g.area)
        return buffered, warnings

    if result.geom_type == "MultiPolygon":
        result = max(result.geoms, key=lambda g: g.area)
        warnings.append("miter 拼环后为 MultiPolygon，取最大块")
    return result, warnings



def compute_edge_setbacks(
    site: SiteInput,
    band: HeightBand,
    orientation_role: OrientationRole,
) -> tuple[list[EdgeSetback], list[float], list[str]]:
    """对红线每条边计算控制退距。"""
    params = site.params
    assert params is not None
    poly = Polygon(_ring(site.site_boundary))
    segs = _edge_segments(list(poly.exterior.coords))
    details: list[EdgeSetback] = []
    distances: list[float] = []
    notes: list[str] = []

    has_neighbors = bool(site.neighbor_buildings)
    if True:
        notes.append("L未知，未计0.5L；仅用B8+道路D")

    if params.district != "other":
        raise ValueError("仅允许 district=other")
    overrides = params.orientation_role_by_band_edge
    evidence = params.orientation_evidence_by_band_edge
    valid_edges = {f"E{i}" for i in range(len(segs))}
    valid_bands = {b.id for b in params.height_bands}
    for band_id, roles in overrides.items():
        if band_id not in valid_bands or set(roles) - valid_edges:
            raise ValueError("未知高度档或边编号")
        for edge_id, role_value in roles.items():
            if role_value not in ("main", "secondary"):
                raise ValueError("朝向必须为 main/secondary")
            if not evidence.get(band_id, {}).get(edge_id, "").strip():
                raise ValueError("逐边朝向覆盖须附独立依据；不能仅据 CAD 距离反推")

    for i, (p0, p1) in enumerate(segs):
        eid = f"E{i}"
        edge_role = overrides.get(band.id, {}).get(eid, orientation_role)
        if eid in overrides.get(band.id, {}):
            notes.append(f"{eid}: orientation={edge_role}; evidence=" + evidence[band.id][eid])
        road = _match_road(p0, p1, site.road_edges)
        b8 = rules.min_boundary_setback_m(
            band.h_m, band.stories_class, edge_role, params.use
        )
        # 邻栋 hook（Phase1 恒 None）
        L = None
        if has_neighbors:
            # 预留：未来用邻栋算 L；现仍 None
            _ = rules.neighbor_setback_hook(site, band, i)
            L = None

        half_l: Optional[float] = None
        if L is not None:
            b_ctrl, half_l, b_basis = rules.boundary_setback_with_L(
                band.h_m, band.stories_class, edge_role, params.use, L
            )
        else:
            b_ctrl, half_l, b_basis = b8, None, "B8"

        if road is not None:
            if road.class_ != "urban":
                raise ValueError("?????????Phase1 ??? urban")
            d = rules.road_setback_m(road.width_m, band.h_m, params.district, params.use)
            # 几何上该边取 max(D, B) 作为内缩量；CSV 仍分列记录基准
            # 注：同边且道路红线与用地红线重合时，图上允许建造线取更严者
            control = max(d, b_ctrl)
            basis = f"max(D_road={d}, {b_basis}={b_ctrl})" if d != b_ctrl else (
                "D_road" if d >= b_ctrl else b_basis
            )
            # 更清晰：若 D 控制
            if d >= b_ctrl:
                basis = "D_road"
                control = d
            else:
                basis = b_basis
                control = b_ctrl
            details.append(
                EdgeSetback(
                    edge_id=eid,
                    edge_type="road",
                    B8_m=b8,
                    D_m=d,
                    L_half_m=half_l,
                    control_m=control,
                    basis=basis,
                )
            )
        else:
            details.append(
                EdgeSetback(
                    edge_id=eid,
                    edge_type="boundary",
                    B8_m=b8,
                    D_m=None,
                    L_half_m=half_l,
                    control_m=b_ctrl,
                    basis=b_basis,
                )
            )
        distances.append(details[-1].control_m)

    return details, distances, notes


def build_envelopes(site: SiteInput) -> tuple[list[BuildableEnvelope], list[str], list[str]]:
    """生成各高度档可建面。"""
    if site.params is None:
        raise ValueError("params 缺失：district/use/height_bands 为必需")
    if site.params.district != "other":
        raise ValueError("冼村北 Phase1 仅允许 params.district='other'（非旧城）；拒绝 old_city")

    poly = Polygon(_ring(site.site_boundary))
    if not poly.is_valid or poly.is_empty:
        raise ValueError("site_boundary 无效")

    warnings: list[str] = []
    missing: list[str] = []
    if not site.neighbor_buildings:
        missing.append("neighbor_buildings")
    if not site.road_edges:
        warnings.append("缺 road_edges：全部边按 B8")

    role = site.params.default_orientation_role
    envelopes: list[BuildableEnvelope] = []

    previous = poly
    if len({b.id for b in site.params.height_bands}) != len(site.params.height_bands):
        raise ValueError("高度档 id 不得重复")
    for band in sorted(site.params.height_bands, key=lambda b: b.h_m):
        details, distances, notes = compute_edge_setbacks(site, band, role)
        env_poly, w2 = offset_polygon_by_edge_distances(poly, distances)
        warnings.extend(w2)
        if not previous.covers(env_poly):
            env_poly = env_poly.intersection(previous)
            notes.append("nested_intersection_with_lower_band")
        if not env_poly.is_empty and (env_poly.geom_type != "Polygon" or env_poly.interiors):
            raise ValueError("嵌套裁剪产生多块或孔洞，当前输出结构不能无损表达")
        previous = env_poly

        coords: Optional[list[tuple[float, float]]] = None
        area = 0.0
        if env_poly.is_empty:
            warnings.append(f"{band.id}: 可建面为空（退距过大）")
            notes = list(notes) + ["empty_envelope"]
        else:
            coords = list(env_poly.exterior.coords)
            area = float(env_poly.area)

        envelopes.append(
            BuildableEnvelope(
                height_band=band.id,
                h_m=band.h_m,
                label=band.label,
                setback_m_by_edge={d.edge_id: d.control_m for d in details},
                setback_basis_by_edge={d.edge_id: d.basis for d in details},
                polygon_coords=coords,
                area_m2=area,
                notes=notes,
                edge_details=details,
            )
        )

    return envelopes, warnings, missing
