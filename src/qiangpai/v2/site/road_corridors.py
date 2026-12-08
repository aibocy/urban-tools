"""Road corridors between paired planned-road redlines (附表九 W).

Outward rays from a site edge miss a near road redline that lies slightly inside the
site redline, so road_pairs cannot pair it with the far edge. This module pairs road
edges with each other: road pieces connected end-to-end form a chain; a perpendicular
ray from the chain to the nearest other road edge gives candidate widths; the width is
accepted when the chain offset by that width coincides with other road edges. The
corridor is the polygon between the chain and its offset. Near edges inside the site
redline are handled the same way because no ray from the site edge is used.
"""
from __future__ import annotations

import math
from collections import defaultdict

from shapely.geometry import LineString, Point, Polygon
from shapely.ops import unary_union

_TOL = 0.01


def _merge_by_handle(segments):
    by = defaultdict(list)
    for h, l in segments:
        if l is not None and l.length > 0:
            by[str(h)].append(l)
    out = {}
    for h, ls in by.items():
        if len(ls) == 1:
            out[h] = ls[0]
            continue
        # stitch consecutive pieces of the same source entity
        coords = list(ls[0].coords)
        rest = ls[1:]
        changed = True
        while rest and changed:
            changed = False
            for i, l in enumerate(rest):
                cs = list(l.coords)
                if math.dist(coords[-1], cs[0]) < _TOL:
                    coords += cs[1:]
                elif math.dist(coords[-1], cs[-1]) < _TOL:
                    coords += cs[::-1][1:]
                elif math.dist(coords[0], cs[-1]) < _TOL:
                    coords = cs[:-1] + coords
                elif math.dist(coords[0], cs[0]) < _TOL:
                    coords = cs[::-1][:-1] + coords
                else:
                    continue
                rest.pop(i); changed = True
                break
        out[h] = LineString(coords) if not rest else unary_union(ls)
    # MultiLineString same handle: keep as union, skip for chaining if multi
    return out


def _node_index():
    nodes = []

    def nid(p):
        for i, q in enumerate(nodes):
            if math.dist(p, q) < _TOL:
                return i
        nodes.append(tuple(p))
        return len(nodes) - 1
    return nid


def _chains(lines):
    nid = _node_index()
    inc = defaultdict(list)
    simple = {h: l for h, l in lines.items() if l.geom_type == 'LineString'}
    for h, l in simple.items():
        for e in (l.coords[0], l.coords[-1]):
            inc[nid(e)].append(h)
    adj = defaultdict(set)
    for n, hs in inc.items():
        u = list(dict.fromkeys(hs))
        if len(u) == 2:
            adj[u[0]].add(u[1]); adj[u[1]].add(u[0])
    seen = set(); comps = []
    for h in simple:
        if h in seen:
            continue
        comp = [h]; seen.add(h); fr = [h]
        while fr:
            x = fr.pop()
            for y in adj[x]:
                if y not in seen:
                    seen.add(y); comp.append(y); fr.append(y)
        comps.append(comp)
    return comps


def _order(comp, lines):
    nid = _node_index()
    inc = defaultdict(list)
    for h in comp:
        l = lines[h]
        inc[nid(l.coords[0])].append(h); inc[nid(l.coords[-1])].append(h)
    ends = [n for n, hs in inc.items() if len(set(hs)) == 1]
    start = ends[0] if ends else nid(lines[comp[0]].coords[0])
    used = set(); coords = []; cur = start
    while True:
        cand = [h for h in dict.fromkeys(inc.get(cur, [])) if h not in used]
        if not cand:
            break
        h = cand[0]; used.add(h)
        cs = list(lines[h].coords)
        if nid(cs[0]) != cur:
            cs = cs[::-1]
        coords += cs[1:] if coords and math.dist(coords[-1], cs[0]) < _TOL else cs
        cur = nid(cs[-1])
    if len(coords) < 2:
        return None
    return LineString(coords)


def _normal(line, s, eps=0.05):
    a = line.interpolate(max(0.0, s - eps)); b = line.interpolate(min(line.length, s + eps))
    dx, dy = b.x - a.x, b.y - a.y
    ll = math.hypot(dx, dy) or 1.0
    return (-dy / ll, dx / ll)


def _points(g):
    if g is None or g.is_empty:
        return []
    if g.geom_type == 'Point':
        return [g]
    out = []
    for q in getattr(g, 'geoms', []):
        out.extend(_points(q))
    return out


def _candidate_widths(part, side, others, samples=29, search=150.0):
    vals = []
    for i in range(1, samples + 1):
        s = part.length * i / (samples + 1)
        p = part.interpolate(s)
        n = _normal(part, s)
        n = (n[0] * side, n[1] * side)
        ray = LineString([(p.x, p.y), (p.x + n[0] * search, p.y + n[1] * search)])
        ds = sorted(p.distance(q) for q in _points(ray.intersection(others)) if p.distance(q) > 0.5)
        if ds:
            vals.append(ds[0])
    clusters = []
    for v in sorted(vals):
        if clusters and v - clusters[-1][-1] <= 0.3:
            clusters[-1].append(v)
        else:
            clusters.append([v])
    out = []
    for c in clusters:
        if len(c) >= max(4, 0.25 * samples):
            out.append((len(c), sorted(c)[len(c) // 2]))
    out.sort(reverse=True)
    return out


def _side_toward_site(part, site):
    """Return +1/-1 for the part normal that points toward the site interior."""
    mid = part.interpolate(0.5, normalized=True)
    n = _normal(part, part.project(mid))
    rp = site.representative_point()
    return 1 if ((rp.x - mid.x) * n[0] + (rp.y - mid.y) * n[1]) > 0 else -1


def _corridor_polygon(line, off):
    parts = []
    for o in (off.geoms if off.geom_type == 'MultiLineString' else [off]):
        if o.is_empty or o.length == 0:
            continue
        poly = Polygon(list(line.coords) + list(o.coords)[::-1]).buffer(0)
        if not poly.is_empty:
            parts.append(poly)
    return unary_union(parts) if parts else Polygon()


def find_road_corridors(site, segments, reach=40.0, abut_tol=2.0, swallow_frac=0.5):
    """Return corridors [{W_m, near, corridor, near_handles, far_handles, ...}] near the site.

    Edges that abut the site (midpoint within abut_tol of the site boundary) only search
    the side pointing away from the site, so a near road edge is not paired through the
    plot to an opposite-side road. Candidate corridors that swallow most of the plot
    (intersection > swallow_frac of site area) are rejected; a true planned road that
    crosses the site as a narrow strip of about width W is still kept. When the same
    near edge yields both a narrow valid road and a much wider through-site candidate,
    the wide override is dropped.
    """
    lines = _merge_by_handle(segments)
    comps = _chains(lines)
    found = []
    site_area = max(site.area, 1e-9)
    boundary = site.boundary
    for comp in comps:
        line = _order(comp, lines)
        if line is None:
            continue
        near = line.intersection(site.buffer(reach))
        if near.is_empty:
            continue
        others_h = [(h, l) for h, l in lines.items() if h not in comp]
        if not others_h:
            continue
        others = unary_union([l for h, l in others_h])
        for part in (near.geoms if near.geom_type == 'MultiLineString' else [near]):
            if part.geom_type != 'LineString' or part.length < 5:
                continue
            toward = _side_toward_site(part, site)
            mid = part.interpolate(0.5, normalized=True)
            # Abutting / just-inside perimeter edges: only search away from the site.
            # Edges deeper inside (true crossing roads) may search both sides.
            abuts = mid.distance(boundary) <= abut_tol
            sides = (-toward,) if abuts else (1, -1)
            for side in sides:
                for support, W in _candidate_widths(part, side, others):
                    if not 1.0 <= W <= 120.0:
                        continue
                    off = part.offset_curve(side * W)
                    if off.is_empty:
                        continue
                    coinc = off.intersection(others.buffer(0.15)).length
                    if coinc < 10.0 or coinc < 0.3 * off.length:
                        continue
                    cor = _corridor_polygon(part, off)
                    if cor.is_empty:
                        continue
                    inter = cor.intersection(site).area
                    if inter < 0.01:
                        continue
                    # Reject opposite-side mismatches that swallow most of the plot.
                    if inter > swallow_frac * site_area:
                        continue
                    # Into-site pairing for non-abutting edges: require strip-like overlap.
                    if side == toward and inter > part.length * W * 1.5 and inter > 0.15 * site_area:
                        continue
                    far = sorted(h for h, l in others_h if off.intersection(l.buffer(0.15)).length > 1.0)
                    near_handles = sorted(h for h in comp if lines[h].intersection(part.buffer(0.05)).length > 1.0)
                    found.append(dict(W_m=round(W, 3), side=side, near=part, offset=off, corridor=cor,
                                      near_handles=near_handles, far_handles=far,
                                      width_source='道路边线链与对侧道路边线垂距（不依赖用地红线外向射线）',
                                      coincidence_m=round(coinc, 2), support=support))
    # drop duplicates: a corridor almost contained in a larger one with the same width
    found.sort(key=lambda c: -c['corridor'].area)
    kept = []
    for c in found:
        dup = False
        for k in kept:
            if abs(k['W_m'] - c['W_m']) < 0.3 and c['corridor'].difference(k['corridor'].buffer(0.05)).area < 0.02 * max(c['corridor'].area, 1e-9):
                dup = True
                break
        if not dup:
            kept.append(c)
    # Same near edge: a wide through-site corridor must not override a valid narrow road.
    by_near = {}
    for c in kept:
        by_near.setdefault(tuple(c['near_handles']), []).append(c)
    final = []
    for _key, group in by_near.items():
        group = sorted(group, key=lambda c: c['W_m'])
        narrow = group[0]
        final.append(narrow)
        for c in group[1:]:
            inter_c = c['corridor'].intersection(site).area
            inter_n = narrow['corridor'].intersection(site).area
            if c['W_m'] > narrow['W_m'] * 2 and inter_c > max(inter_n * 5, 0.1 * site_area):
                continue
            final.append(c)
    return final


def attach_corridor_widths(site, roads, corridors):
    """Fill W_m / near / far on site-edge road rows from corridors.

    A site edge is associated with a corridor when the corridor (road surface) touches the
    edge, or the near road edge of the corridor runs along the site edge (within 2 m,
    parallel), including when the road edge lies slightly inside the site.
    """
    from qiangpai.v3.geometry import edges
    es = list(edges(site))
    out = []
    for e, r in zip(es, roads):
        row = dict(r)
        best = None
        for c in corridors:
            inter = e['line'].intersection(c['corridor'].buffer(0.05)).length
            d_near = e['line'].distance(c['near'])
            # parallelism
            a, b = c['near'].coords[0], c['near'].coords[-1]
            # local tangent of near at closest point
            q = c['near'].interpolate(c['near'].project(e['line'].interpolate(0.5, normalized=True)))
            s = c['near'].project(q)
            n = _normal(c['near'], s)
            t = (-n[1], n[0])
            dot = abs(t[0] * e['t'][0] + t[1] * e['t'][1])
            parallel = dot >= math.cos(math.radians(8))
            if inter > 1.0 or (parallel and d_near <= 2.0):
                score = (inter, -d_near)
                if best is None or score > best[0]:
                    best = (score, c, d_near)
        if best is not None:
            c = best[1]
            if row.get('W_m') is None:
                row['W_m'] = c['W_m']
                row['width_source'] = c['width_source']
            if row.get('near') is None:
                row['near'] = c['near']
            row['corridor_near_handles'] = c['near_handles']
            row['corridor_far_handles'] = c['far_handles']
            row['road_corridor'] = True
        out.append(row)
    return out


def land_side_offset(corridor, near, D):
    """Offset of the near road edge by D on the side away from the road surface (corridor)."""
    best = None
    for sign in (1, -1):
        off = near.offset_curve(sign * D)
        if off.is_empty:
            continue
        inside = off.intersection(corridor.buffer(0.05)).length
        score = inside / max(off.length, 1e-9)
        if best is None or score < best[0]:
            best = (score, off)
    return None if best is None else best[1]


def unpaired_near_roads(site, segments, corridors, adjacency=2.0):
    """Road edges close to the site (within adjacency, or crossing it) that no corridor paired."""
    lines = _merge_by_handle(segments)
    paired = set()
    for c in corridors:
        paired.update(c.get('near_handles') or [])
        paired.update(c.get('far_handles') or [])
    out = []
    for h, l in lines.items():
        if h in paired:
            continue
        if l.distance(site) <= adjacency or l.intersects(site):
            # ignore far edge of a road whose near edge is paired? if not paired, warn
            out.append(h)
    return sorted(out)
