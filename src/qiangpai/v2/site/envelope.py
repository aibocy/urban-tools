"""P1 Article 36 退界 envelope + Article 35/37 退距 range.

退界范围: inset from the site redline by max(B8, 0.5L) only — no 附表九 roads.
退距范围: per redline edge, road uses 附表九 D converted to redline inset;
neighbors extrude parallel to each opposing wall by L into the site;
overlapping constraints take the stricter envelope (union of exclusions).
方案示意，非报批。
"""
import math
from shapely.geometry import LineString, MultiLineString, Polygon, mapping, Point
from shapely.geometry.polygon import orient
from shapely.ops import linemerge, unary_union
from qiangpai.v3.engine import orientation_for_edge, facing_height, opposite
from qiangpai.v3.geometry import edges, inset, arc_inset
from qiangpai.v3.rules import BANDS, b8, d9, is_highrise
from .spacing import spacing_cell
from qiangpai.layout.north import to_north


_FACING_COS_MIN = math.cos(math.radians(45.0)) - 1e-9


def projection_interval(edge, geometry):
    parts=list(geometry.geoms) if geometry.geom_type=='MultiPolygon' else [geometry]
    points=[p for part in parts for p in part.exterior.coords]
    values=[(p[0]-edge['a'][0])*edge['t'][0]+(p[1]-edge['a'][1])*edge['t'][1] for p in points]
    lo=max(0.,min(values));hi=min(edge['length'],max(values))
    return (lo,hi) if hi-lo>1e-9 else None


def projected_strip(edge, interval, distance):
    a=[edge['a'][i]+edge['t'][i]*interval[0] for i in range(2)]
    b=[edge['a'][i]+edge['t'][i]*interval[1] for i in range(2)]
    return Polygon([a,b,[b[i]-edge['n'][i]*distance for i in range(2)],[a[i]-edge['n'][i]*distance for i in range(2)]])


def pair_spacing(site,edge,building,band,cfg,height):
    geom=to_north(building.get('classification_geometry',building['geometry']),cfg.get('north_angle_deg',0))
    neighbor=dict(geom=mapping(geom),height_for_spacing_m=height,height_floors=building.get('floors'),use=building.get('use','residential'))
    n=edge['n'];angle=math.radians(cfg.get('north_angle_deg',0))
    nx=n[0]*math.cos(angle)-n[1]*math.sin(angle);ny=n[0]*math.sin(angle)+n[1]*math.cos(angle)
    sector=('E' if nx>0 else 'W') if abs(nx)>abs(ny) else ('N' if ny>0 else 'S')
    h=cfg['height_references'][band];high=cfg.get('project_floors',{}).get(band,h/3)>=10
    if cfg.get('use')=='nonresidential':
        high=h>24
    form=cfg.get('proposed_form',{}).get(band,'slab');ew=cfg.get('proposed_axis','NS')=='EW'
    pc=dict(row=4 if high and form=='tower' else (2 if high else 0)+ew,col=8 if high and form=='tower' else (4 if high else 0)+2*ew,orientation='东西向' if ew else '南北向',azimuth_deg=0 if ew else 90)
    c=spacing_cell(neighbor,h,form,cfg['district_code'],sector,pc,cfg.get('old_city_authorized',False),cfg['parcel_id'],proposed_use=cfg.get('use','residential'))
    return c['L_m'],c['rule_ref'],str(c)


def _road_inset_on_redline(edge, road, D, site):
    """Convert 附表九 D onto the site redline: inset = max(0, D − signed gap).

    Near road outside → inset = max(0, D − dist).
    Near road inside the site → inset = D + dist (so the line sits D landward of near).
    Non-adjacent / missing D → 0 (not frontage).
    """
    if D is None or not road.get('adjacent') or road.get('road_dist_m') is None:
        return 0.0
    dist = float(road['road_dist_m'])
    near = road.get('near')
    if near is not None and not near.is_empty:
        mid = near.interpolate(0.5, normalized=True)
        if site.contains(Point(mid.x, mid.y)) or site.buffer(1e-6).contains(Point(mid.x, mid.y)):
            return float(D) + dist
    return max(0.0, float(D) - dist)


def _clean(geom, site=None):
    geom = geom.buffer(0)
    if site is not None:
        geom = geom.intersection(site).buffer(0)
    min_area = 1.0  # drop sub-m² boolean dust so a simple site stays one region
    if geom.geom_type == 'MultiPolygon':
        kept = [p for p in geom.geoms if p.area > min_area]
        geom = unary_union(kept) if kept else Polygon()
    elif geom.geom_type == 'GeometryCollection':
        polys = [g for g in geom.geoms if g.geom_type in ('Polygon', 'MultiPolygon') and not g.is_empty]
        geom = unary_union(polys).buffer(0) if polys else Polygon()
        if geom.geom_type == 'MultiPolygon':
            kept = [p for p in geom.geoms if p.area > min_area]
            geom = unary_union(kept) if kept else Polygon()
    elif geom.geom_type == 'Polygon' and geom.area <= min_area:
        geom = Polygon()
    return geom


def construct(site, road_info, buildings, cfg, blocks=()):
    """Article 36 退界包络: max(B8, 0.5L) from the site redline only — no roads."""
    proxy = cfg.get('_edge_proxy', site)
    es = list(edges(proxy))
    envs = {}
    rows = []
    controls = []
    previous = site
    sensitivity = {}
    mode = cfg.get('sunlight_spacing', 'auto')
    if mode not in ('auto', 'off'):
        raise ValueError('sunlight_spacing只能为auto/off；不接受CAD派生固定距离')
    use = cfg.get('use', 'residential')
    axis = cfg.get('proposed_axis', 'NS')
    for band in cfg.get('scenario_bands', BANDS):
        distances = []
        pair_cuts = []
        band_rows = []
        for e, r in zip(es, road_info):
            orientation, basis = orientation_for_edge(proxy, e, r, use=use, proposed_axis=axis)
            highrise = is_highrise(cfg['use'], cfg['height_references'][band], cfg.get('project_floors', {}).get(band, cfg['height_references'][band] / 3)) if cfg['district_code'] == 'old_city' else None
            if highrise is None and use == 'nonresidential':
                highrise = cfg['height_references'][band] > 24
            B8 = b8(band, orientation, use, cfg['height_references'][band], highrise=highrise)
            # Keep D on the row for diagnostics / 退距 consumers; it does NOT enter 退界.
            D = d9(r['W_m'], band, cfg['district_code'], cfg.get('old_city_authorized', False), cfg['parcel_id']) if r['W_m'] is not None else None
            edge_controls = []

            def record(kind, value, **kw):
                item = dict(
                    parcel_id=cfg['parcel_id'], height_band=band, edge_id=e['id'], constraint=kind,
                    value_m=value, B8_m=B8, L_pair_m=None,
                    neighbor_id='', neighbor_height_source=None, neighbor_H_m=None,
                    neighbor_H_low_m=None, neighbor_H_high_m=None, neighbor_distance_m=None,
                    road_W_m=r['W_m'], road_distance_m=r['road_dist_m'], D_m=D,
                    applicable=True, status='known', source='', selected_marker_xy='',
                    rule_cite='', winner='', max_required_m=None,
                    edge_orientation=orientation, orientation_basis=basis,
                )
                item.update(kw)
                edge_controls.append(item)

            record('B8', B8, source=f'{orientation}/{band}/{use}', rule_cite='第三十六条/附表八')
            # Road D is not a 退界 candidate (moved to 退距). Keep a non-governing diagnostic row.
            road_inset = _road_inset_on_redline(e, r, D, site)
            record(
                'road_D_minus_gap', road_inset if D is not None else None,
                source='临路退距用：折算到用地红线的 D；不进入退界',
                applicable=False, status='spacing_only' if D is not None else 'unknown',
                rule_cite='第三十七条/附表九' + cfg['district_code'] + '民用（退距层）',
            )
            accepted = []
            half_items = []
            for building in buildings:
                ok, gap, reason = opposite(e, building, buildings, blocks, site)
                h, hlo, hhi, status, marker = facing_height(building, e)
                L, cite, note = pair_spacing(proxy, e, building, band, cfg, h)
                LL = pair_spacing(proxy, e, building, band, cfg, hlo)[0]
                LU = pair_spacing(proxy, e, building, band, cfg, hhi)[0]
                alternatives = [pair_spacing(proxy, e, building, band, cfg, m['height'])[0] for m in building.get('height_markers', [])]
                valid = [v for v in alternatives if v is not None]
                interval = projection_interval(e, building['geometry'])
                apply_half = interval is not None and ok and L is not None and mode == 'auto'
                if apply_half:
                    pair_cuts.append(projected_strip(e, interval, L / 2))
                    rec_kw = dict(
                        neighbor_id=building['id'], neighbor_height_source=building.get('height_source'),
                        neighbor_H_m=h, L_pair_m=L, source=note, rule_cite='第三十六条；' + cite,
                        projection_interval_m=list(interval), scope='opposite_projection_only',
                    )
                    record('0.5L_pair_' + building['id'], L / 2, **rec_kw)
                    half_items.append(edge_controls[-1])
                if ok and L is not None and gap is not None and gap > L:
                    reason += '；现状距离已超过L，不参与'
                if mode == 'off':
                    reason += '；日照/间距配对开关off（仅保留本建筑退界）'
                record(
                    'neighbor_' + building['id'], None,
                    neighbor_id=building['id'], neighbor_height_source=building.get('height_source'),
                    neighbor_H_m=h, neighbor_H_low_m=hlo, neighbor_H_high_m=hhi,
                    neighbor_distance_m=gap, L_pair_m=L, applicable=False, status=status,
                    source='全间距改由退距范围（红线折算）执行；' + reason + '；' + note,
                    selected_marker_xy=str(marker), rule_cite='第三十五条；' + cite,
                )
                if ok:
                    accepted.append((building, h, gap, L, status, note, cite, False))

            half_max = max((it['value_m'] for it in half_items), default=0.0) or 0.0
            edge_setback = max(B8, half_max)
            if half_max > B8 + 1e-9:
                # 0.5L controls this edge; B8 must not also draw as a governing 退界 line.
                half_winner = next(it['constraint'] for it in half_items if abs(it['value_m'] - half_max) < 1e-8)
                for item in edge_controls:
                    if item['constraint'].startswith('0.5L_pair_'):
                        # Each half-L segment governs if it is at least as deep as B8.
                        item['winner'] = item['constraint'] if item['value_m'] >= B8 - 1e-9 else half_winner
                        item['max_required_m'] = max(B8, item['value_m'])
                    elif item['constraint'] == 'B8':
                        item['winner'] = half_winner
                        item['max_required_m'] = edge_setback
                    else:
                        item['winner'] = half_winner
                        item['max_required_m'] = edge_setback
            else:
                for item in edge_controls:
                    if item['constraint'] == 'B8':
                        item['winner'] = 'B8'
                        item['max_required_m'] = B8
                    elif item['constraint'].startswith('0.5L_pair_'):
                        item['winner'] = 'B8'
                        item['max_required_m'] = B8
                    else:
                        item['winner'] = 'B8'
                        item['max_required_m'] = B8
            controls.extend(edge_controls)
            for b, h, gap, L, status, note, cite, applicable in accepted or [(None, None, None, None, 'unknown', '无相对已知邻楼', '第三十五条', False)]:
                band_rows.append(dict(
                    parcel_id=cfg['parcel_id'], district_code=cfg['district_code'], edge_id=e['id'],
                    edge_type='road' if r['adjacent'] else 'remote_road' if D is not None else 'boundary',
                    edge_orientation=orientation, orientation_basis=basis, height_band=band,
                    W_m=r['W_m'], road_dist_m=r['road_dist_m'], D_m=D, B8_m=B8,
                    neighbor_id=b['id'] if b else '', neighbor_H_m=h, L_m=L, L_status=status,
                    s_control_m=edge_setback,
                    formula_note=f'退界 B=max(B8,0.5L_pair)；道路D不进入退界（改退距）；B8={B8}；half_max={half_max}；{note}',
                    rule_cite='第三十六条/附表八' + ('；' + cite if cite else ''),
                    normal_direction=('E' if e['n'][0] > 0 else 'W') if abs(e['n'][0]) > abs(e['n'][1]) else ('N' if e['n'][1] > 0 else 'S'),
                    normal_x=e['n'][0], normal_y=e['n'][1],
                    edge_geometry='原始顶点弦编号；弧段0.01m离散',
                    H_ref_m=cfg['height_references'][band],
                    proposed_form=cfg.get('proposed_form', {}).get(band, 'slab'),
                    neighbor_gap_m=gap, B_m=B8, control_rule='0.5L' if half_max > B8 + 1e-9 else 'B8',
                ))
            distances.append(B8)
        def solve(cuts):
            geom = arc_inset(site, distances, proxy, cfg['_source_bulges']) if any(cfg.get('_source_bulges', [])) else inset(site, distances, proxy)
            for cut in cuts:
                geom = geom.difference(cut)
            return _clean(geom.intersection(previous).intersection(site), site)
        env = solve(pair_cuts)
        sensitivity[band] = dict(
            selected_area_m2=env.area, low_height_area_m2=env.area, high_height_area_m2=env.area,
            note='退界仅 max(B8,0.5L)；道路退让改由退距范围承担',
        )
        envs[band] = env
        previous = env
        rows.extend(band_rows)
    return envs, rows, sensitivity, controls


def _extract_lines(geom, min_len=1e-4):
    if geom is None or geom.is_empty:
        return []
    merged = linemerge(geom) if geom.geom_type in ('MultiLineString', 'GeometryCollection') else geom
    out = []
    if merged.geom_type == 'LineString':
        if merged.length > min_len:
            out.append(merged)
    elif merged.geom_type in ('MultiLineString', 'GeometryCollection'):
        for g in merged.geoms:
            if g.geom_type == 'LineString' and g.length > min_len:
                out.append(g)
    return out


def _mitre_point(vertex, n1, n2, L):
    """Exact intersection of offset lines n1·(p - vertex) = L and n2·(p - vertex) = L."""
    det = n1[0] * n2[1] - n1[1] * n2[0]
    if abs(det) < 1e-6:
        return None
    r1 = L + n1[0] * vertex[0] + n1[1] * vertex[1]
    r2 = L + n2[0] * vertex[0] + n2[1] * vertex[1]
    return ((r1 * n2[1] - n1[1] * r2) / det, (n1[0] * r2 - r1 * n2[0]) / det)


def neighbor_wall_parallel_cut(edge, building, L, site):
    """Extrude each site-facing wall of ``building`` along its own outward normal by ``L``.

    Returns ``(cut_in_site, offset_lines)`` where:
    - ``cut_in_site`` is the exclusion polygon clipped to ``edge``'s normal corridor and ``site``.
    - ``offset_lines`` is a list of ``LineString``s representing the wall-parallel front
      boundary at exact perpendicular distance ``L`` inside ``corridor ∩ site``.
    """
    L = float(L)
    if L <= 1e-9:
        return Polygon(), []
    geom = building['geometry']
    parts = list(geom.geoms) if geom.geom_type == 'MultiPolygon' else [geom]
    en = edge['n']
    in_nx, in_ny = -en[0], -en[1]

    cut_parts = []
    raw_offset_segs = []
    for part in parts:
        if part.is_empty or part.geom_type != 'Polygon':
            continue
        ring = list(orient(part, sign=1).exterior.coords)[:-1]
        n_pts = len(ring)
        if n_pts < 3:
            continue
        segs = []
        for i in range(n_pts):
            p0 = ring[i]
            p1 = ring[(i + 1) % n_pts]
            dx, dy = p1[0] - p0[0], p1[1] - p0[1]
            seg_len = math.hypot(dx, dy)
            if seg_len < 1e-6:
                continue
            nw = (dy / seg_len, -dx / seg_len)  # outward normal of CCW polygon
            dot_in = nw[0] * in_nx + nw[1] * in_ny
            segs.append((i, p0, p1, nw, dot_in))
        facing = [w for w in segs if w[4] >= _FACING_COS_MIN]
        if not facing:
            facing = [w for w in segs if w[4] > 1e-6]
        if not facing:
            continue
        by_idx = {w[0]: w for w in facing}
        for i, p0, p1, nw, _ in facing:
            q0 = (p0[0] + nw[0] * L, p0[1] + nw[1] * L)
            q1 = (p1[0] + nw[0] * L, p1[1] + nw[1] * L)
            line_start = q0
            line_end = q1

            prev_w = by_idx.get((i - 1) % n_pts)
            if prev_w is not None:
                n1 = prev_w[3]
                det = n1[0] * nw[1] - n1[1] * nw[0]
                if det > 1e-6:
                    mp = _mitre_point(p0, n1, nw, L)
                    if mp is not None:
                        q_prev = (p0[0] + n1[0] * L, p0[1] + n1[1] * L)
                        patch = Polygon([p0, q_prev, mp, q0]).buffer(0)
                        if not patch.is_empty and patch.area > 1e-9:
                            cut_parts.append(patch)
                        line_start = mp

            next_w = by_idx.get((i + 1) % n_pts)
            if next_w is not None:
                n2 = next_w[3]
                det = nw[0] * n2[1] - nw[1] * n2[0]
                if det > 1e-6:
                    mp = _mitre_point(p1, nw, n2, L)
                    if mp is not None:
                        line_end = mp

            strip = Polygon([p0, p1, q1, q0]).buffer(0)
            if not strip.is_empty and strip.area > 1e-9:
                cut_parts.append(strip)
            if math.hypot(line_end[0] - line_start[0], line_end[1] - line_start[1]) > 1e-6:
                raw_offset_segs.append(LineString([line_start, line_end]))

    if not cut_parts:
        return Polygon(), []

    raw_cut = unary_union(cut_parts).buffer(0)
    reach = max(L, float(geom.length), float(edge['length']), float(site.length)) * 3.0 + 10.0
    a, b = edge['a'], edge['b']
    corridor = Polygon([
        (a[0] + en[0] * reach, a[1] + en[1] * reach),
        (b[0] + en[0] * reach, b[1] + en[1] * reach),
        (b[0] - en[0] * reach, b[1] - en[1] * reach),
        (a[0] - en[0] * reach, a[1] - en[1] * reach),
    ])
    cut_in_site = raw_cut.intersection(corridor).intersection(site).buffer(0)
    if cut_in_site.is_empty or cut_in_site.area <= 1e-6:
        return Polygon(), []

    front_lines = []
    if raw_offset_segs:
        # Keep only the exterior front portions of wall-parallel offset lines inside corridor ∩ site.
        front_raw = unary_union(raw_offset_segs).intersection(raw_cut.boundary.buffer(1e-3))
        front_clipped = front_raw.intersection(corridor).intersection(site.buffer(1e-6))
        front_lines = _extract_lines(front_clipped, min_len=0.05)
    return cut_in_site, front_lines


def _depth_segments_on_edge(edge, cut_geom):
    """Project a cut polygon's boundary onto edge-local (t, inward_depth) linear segments."""
    a = edge['a']
    et = edge['t']
    en = edge['n']
    edge_len = float(edge['length'])
    segs = []
    parts = list(cut_geom.geoms) if cut_geom.geom_type in ('MultiPolygon', 'GeometryCollection') else [cut_geom]
    for part in parts:
        if part.is_empty or part.geom_type != 'Polygon':
            continue
        coords = list(part.exterior.coords)
        for u, v in zip(coords, coords[1:]):
            t0 = (u[0] - a[0]) * et[0] + (u[1] - a[1]) * et[1]
            d0 = -((u[0] - a[0]) * en[0] + (u[1] - a[1]) * en[1])
            t1 = (v[0] - a[0]) * et[0] + (v[1] - a[1]) * et[1]
            d1 = -((v[0] - a[0]) * en[0] + (v[1] - a[1]) * en[1])
            if abs(t1 - t0) <= 1e-7:
                continue
            if t0 > t1:
                t0, d0, t1, d1 = t1, d1, t0, d0
            if t1 <= 0.0 or t0 >= edge_len:
                continue
            if t0 < 0.0:
                d0 = d0 + (d1 - d0) * (0.0 - t0) / (t1 - t0)
                t0 = 0.0
            if t1 > edge_len:
                d1 = d0 + (d1 - d0) * (edge_len - t0) / (t1 - t0)
                t1 = edge_len
            if t1 - t0 > 1e-7:
                segs.append((t0, d0, t1, d1))
    return segs


def _eval_depth(segs, t):
    best = 0.0
    for t0, d0, t1, d1 in segs:
        if t0 - 1e-9 <= t <= t1 + 1e-9:
            val = d0 + (d1 - d0) * (t - t0) / (t1 - t0)
            if val > best:
                best = val
    return best


def _solve_edge_winner_intervals(edge_len, road_inset, neighbor_profiles, eps=0.05):
    """Exact 1D piecewise-linear upper envelope of road_inset and neighbor depth profiles.

    ``neighbor_profiles`` is a list of ``(constraint_name, segs)`` where ``segs`` is
    a list of ``(t0, d0, t1, d1)`` linear segments in edge-local coordinates.
    Returns ``(road_win_ivs, nb_win_ivs_by_name, edge_max_depth)``.
    """
    all_segs = []
    if road_inset > 1e-9:
        all_segs.append((0.0, float(road_inset), edge_len, float(road_inset)))
    for _, segs in neighbor_profiles:
        all_segs.extend(segs)

    events = [0.0, edge_len]
    for t0, _, t1, _ in all_segs:
        events.append(max(0.0, min(edge_len, t0)))
        events.append(max(0.0, min(edge_len, t1)))

    n_seg = len(all_segs)
    for i in range(n_seg):
        t0, d0, t1, d1 = all_segs[i]
        m0 = (d1 - d0) / (t1 - t0)
        for j in range(i + 1, n_seg):
            s0, e0, s1, e1 = all_segs[j]
            lo = max(t0, s0)
            hi = min(t1, s1)
            if hi <= lo + 1e-7:
                continue
            m1 = (e1 - e0) / (s1 - s0)
            if abs(m0 - m1) <= 1e-9:
                continue
            # d0 + m0*(t - t0) = e0 + m1*(t - s0)
            t_x = ((e0 - m1 * s0) - (d0 - m0 * t0)) / (m0 - m1)
            if lo + 1e-7 < t_x < hi - 1e-7:
                events.append(t_x)

    events.sort()
    pts = []
    for t in events:
        if not pts or t - pts[-1] > 1e-6:
            pts.append(t)

    road_raw = []
    nb_raw = {name: [] for name, _ in neighbor_profiles}
    edge_max = float(road_inset) if road_inset > 1e-9 else 0.0

    for ta, tb in zip(pts, pts[1:]):
        if tb - ta <= 1e-6:
            continue
        tm = 0.5 * (ta + tb)
        d_road = float(road_inset) if road_inset > 1e-9 else 0.0
        nb_vals = [(name, _eval_depth(segs, tm)) for name, segs in neighbor_profiles]
        d_best = max([d_road] + [v for _, v in nb_vals])
        if d_best > edge_max:
            edge_max = d_best
        if d_best <= 1e-9:
            continue
        if d_road > 1e-9 and d_road >= d_best - 1e-5:
            road_raw.append((ta, tb))
        for name, v in nb_vals:
            if v > 1e-9 and v >= d_best - 1e-5:
                nb_raw[name].append((ta, tb))

    def _merge(ivs):
        if not ivs:
            return []
        merged = [ivs[0]]
        for lo, hi in ivs[1:]:
            if lo <= merged[-1][1] + 1e-4:
                merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
            else:
                merged.append((lo, hi))
        return [(lo, hi) for lo, hi in merged if hi - lo > eps]

    return _merge(road_raw), {name: _merge(ivs) for name, ivs in nb_raw.items()}, edge_max


def _inset_stats_for_lines(edge, lines):
    """Compute (min, mid, max) perpendicular inward depth from ``edge`` to ``lines``."""
    if not lines:
        return None
    a = edge['a']
    en = edge['n']
    depths = []
    for ln in lines:
        steps = max(4, min(40, int(math.ceil(ln.length * 2))))
        for i in range(steps + 1):
            pt = ln.interpolate(i / steps, normalized=True)
            d = -((pt.x - a[0]) * en[0] + (pt.y - a[1]) * en[1])
            depths.append(max(0.0, d))
    longest = max(lines, key=lambda g: g.length)
    mid_pt = longest.interpolate(0.5, normalized=True)
    mid_d = max(0.0, -((mid_pt.x - a[0]) * en[0] + (mid_pt.y - a[1]) * en[1]))
    return min(depths), mid_d, max(depths)


def construct_spacing_range(site, road_info, buildings, cfg, blocks=()):
    """退距范围: road uses redline-parallel D inset; neighbors extrude L parallel to opposing walls.

    - Road (frontage only): inset = D converted onto the site redline.
    - Neighbor: extrude each site-facing wall of the opposing neighbor by L along the wall's
      own outward normal (sharp mitred corners between adjacent facing walls; clipped to the
      edge corridor and site).
    - Overlapping constraints take the stricter envelope (union of exclusions).
    """
    proxy = cfg.get('_edge_proxy', site)
    es = list(edges(proxy))
    ranges = {}
    controls = []
    mode = cfg.get('sunlight_spacing', 'auto')
    use = cfg.get('use', 'residential')
    axis = cfg.get('proposed_axis', 'NS')
    for band in cfg.get('scenario_bands', BANDS):
        distances = []
        neighbor_cuts = []
        band_controls = []
        nb_geom_refs = []  # (control_item, edge, offset_lines)
        for e, r in zip(es, road_info):
            orientation, basis = orientation_for_edge(proxy, e, r, use=use, proposed_axis=axis)
            D = d9(r['W_m'], band, cfg['district_code'], cfg.get('old_city_authorized', False), cfg['parcel_id']) if (r.get('W_m') is not None and r.get('adjacent')) else None
            road_inset = _road_inset_on_redline(e, r, D, site)
            distances.append(road_inset)

            edge_controls = []

            def record(kind, value, **kw):
                item = dict(
                    parcel_id=cfg['parcel_id'], height_band=band, edge_id=e['id'], constraint=kind,
                    value_m=value, B8_m=None, L_pair_m=None,
                    neighbor_id='', neighbor_height_source=None, neighbor_H_m=None,
                    neighbor_H_low_m=None, neighbor_H_high_m=None, neighbor_distance_m=None,
                    road_W_m=r['W_m'] if r.get('adjacent') else None,
                    road_distance_m=r['road_dist_m'] if r.get('adjacent') else None,
                    D_m=D, applicable=True, status='known', source='', selected_marker_xy='',
                    rule_cite='', winner='', max_required_m=None,
                    edge_orientation=orientation, orientation_basis=basis, layer='spacing',
                )
                item.update(kw)
                edge_controls.append(item)

            if D is not None and road_inset > 1e-9:
                record(
                    'road_D_spacing', road_inset,
                    source=f'临路 D={D} 折算到红线 inset={road_inset:.3f}',
                    rule_cite='第三十七条/附表九' + cfg['district_code'] + '民用',
                )
            elif D is not None:
                record(
                    'road_D_spacing', 0.0,
                    source=f'临路 D={D} 但 gap≥D，红线 inset=0',
                    applicable=False, rule_cite='第三十七条/附表九' + cfg['district_code'] + '民用',
                )

            neighbor_profiles = []  # (constraint_name, depth_segs)
            neighbor_max_depths = {}
            for building in buildings:
                ok, gap, reason = opposite(e, building, buildings, blocks, site)
                if not ok or gap is None:
                    continue
                h, hlo, hhi, status, marker = facing_height(building, e)
                L, cite, note = pair_spacing(proxy, e, building, band, cfg, h)
                interval = projection_interval(e, building['geometry'])
                if L is None or interval is None or mode != 'auto':
                    continue
                cut_geom, offset_lines = neighbor_wall_parallel_cut(e, building, L, site)
                if cut_geom.is_empty or cut_geom.area <= 1e-6:
                    continue
                depth_segs = _depth_segments_on_edge(e, cut_geom)
                if not depth_segs:
                    continue
                neighbor_cuts.append(cut_geom)
                constraint_name = 'neighbor_spacing_' + building['id']
                neighbor_profiles.append((constraint_name, depth_segs))
                nb_max_d = max(max(s[1], s[3]) for s in depth_segs)
                neighbor_max_depths[constraint_name] = nb_max_d

                stats = _inset_stats_for_lines(e, offset_lines)
                if stats is not None:
                    ins_min, ins_mid, ins_max = stats
                else:
                    ins_min = min(min(s[1], s[3]) for s in depth_segs)
                    ins_max = nb_max_d
                    ins_mid = 0.5 * (ins_min + ins_max)

                offset_geom_obj = (
                    offset_lines[0] if len(offset_lines) == 1
                    else MultiLineString(offset_lines) if len(offset_lines) > 1
                    else None
                )
                record(
                    constraint_name, round(ins_mid, 4),
                    neighbor_id=building['id'], neighbor_height_source=building.get('height_source'),
                    neighbor_H_m=h, L_pair_m=L, neighbor_distance_m=gap,
                    inset_min_m=round(ins_min, 4),
                    inset_mid_m=round(ins_mid, 4),
                    inset_max_m=round(ins_max, 4),
                    inset_varies=bool(ins_max - ins_min > 0.15),
                    offset_geometry=mapping(offset_geom_obj) if offset_geom_obj is not None else None,
                    source=note, rule_cite='第三十五条；' + cite,
                    projection_interval_m=list(interval),
                    selected_marker_xy=str(marker), status=status,
                    applicable=ins_max > 1e-9,
                )
                nb_geom_refs.append((edge_controls[-1], e, offset_lines))

            edge_len = float(e['length'])
            road_win_ivs, nb_win_ivs, edge_max = _solve_edge_winner_intervals(
                edge_len, road_inset, neighbor_profiles, eps=0.05,
            )
            top_nb = max(neighbor_max_depths, key=neighbor_max_depths.get) if neighbor_max_depths else ''

            if edge_max <= 1e-9:
                for item in edge_controls:
                    item['winner'] = ''
                    item['max_required_m'] = 0.0
                    item['applicable'] = False
                    item['winner_intervals_m'] = []
            else:
                for item in edge_controls:
                    kind = item['constraint']
                    if kind == 'road_D_spacing':
                        if road_win_ivs:
                            item['winner'] = 'road_D_spacing'
                            item['max_required_m'] = road_inset
                            item['winner_intervals_m'] = [[round(a, 4), round(b, 4)] for a, b in road_win_ivs]
                        else:
                            item['winner'] = top_nb or ''
                            item['max_required_m'] = round(edge_max, 4)
                            item['winner_intervals_m'] = []
                    elif kind.startswith('neighbor_spacing_'):
                        win_parts = nb_win_ivs.get(kind, [])
                        if win_parts:
                            item['winner'] = kind
                            item['max_required_m'] = round(max(road_inset, neighbor_max_depths.get(kind, 0.0)), 4)
                            item['winner_intervals_m'] = [[round(a, 4), round(b, 4)] for a, b in win_parts]
                            if len(win_parts) == 1:
                                item['projection_interval_m'] = [win_parts[0][0], win_parts[0][1]]
                        else:
                            # Lost everywhere along this edge to road or deeper neighbor(s).
                            if road_inset >= neighbor_max_depths.get(kind, 0.0) - 1e-6 and road_inset > 1e-9:
                                item['winner'] = 'road_D_spacing'
                            else:
                                item['winner'] = top_nb or kind
                            item['max_required_m'] = round(edge_max, 4)
                            item['winner_intervals_m'] = []
                    else:
                        item['winner'] = 'road_D_spacing' if road_win_ivs and road_inset >= edge_max - 1e-9 else (top_nb or '')
                        item['max_required_m'] = round(edge_max, 4)
                        item['winner_intervals_m'] = []
            band_controls.extend(edge_controls)

        geom = arc_inset(site, distances, proxy, cfg['_source_bulges']) if any(cfg.get('_source_bulges', [])) else inset(site, distances, proxy)
        for cut in neighbor_cuts:
            geom = geom.difference(cut)
        # Crossing / inside planned-road corridors: keep pavement+D out of 退距 (frontage
        # already covered by edge inset; corridor catch handles near-inside cases like Tanbu).
        for c in cfg.get('_road_corridors', []) or []:
            try:
                Dc = d9(c['W_m'], band, cfg['district_code'], cfg.get('old_city_authorized', False), cfg['parcel_id'])
            except Exception:
                continue
            geom = geom.difference(c['corridor'].buffer(Dc, join_style=2))
        rng = _clean(geom, site)
        ranges[band] = rng

        # Refine surviving wall-parallel offset lines & redline inset stats against the final
        # spacing_range boundary (after cross-edge cuts and road corridors).
        if not rng.is_empty:
            bnd_buf = rng.boundary.buffer(0.05)
            for item, e, offset_lines in nb_geom_refs:
                if not offset_lines:
                    continue
                surviving = _extract_lines(unary_union(offset_lines).intersection(bnd_buf), min_len=0.05)
                if not surviving:
                    continue
                stats = _inset_stats_for_lines(e, surviving)
                if stats is not None:
                    ins_min, ins_mid, ins_max = stats
                    item['inset_min_m'] = round(ins_min, 4)
                    item['inset_mid_m'] = round(ins_mid, 4)
                    item['inset_max_m'] = round(ins_max, 4)
                    item['inset_varies'] = bool(ins_max - ins_min > 0.15)
                    item['value_m'] = round(ins_mid, 4)
                surv_geom = surviving[0] if len(surviving) == 1 else MultiLineString(surviving)
                item['offset_geometry'] = mapping(surv_geom)

        controls.extend(band_controls)
    return ranges, controls
