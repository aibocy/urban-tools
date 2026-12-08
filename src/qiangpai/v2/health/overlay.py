"""Shared geometry checks; all containment uses the same millimetre tolerance."""
import numpy as np
from shapely.geometry import Polygon, box, mapping
from shapely.ops import unary_union
from qiangpai.layout.north import to_north, to_world


def covers_tol(a, b, tol_m=0.001):
    if tol_m < 0:
        raise ValueError('tol_m must be nonnegative')
    return a.buffer(tol_m).covers(b)


def overlay(envelope, exclusions=(), obstacles=(), buildings=()):
    occupied = unary_union(list(buildings))
    forbidden = unary_union(list(exclusions))
    return dict(disclaimer='方案示意，非报批',outside_area_m2=occupied.difference(envelope).area,
                covered=covers_tol(envelope, occupied),
                exclusion_overlap_m2=occupied.intersection(forbidden).area,
                min_margin_m=None if occupied.is_empty else occupied.distance(envelope.boundary),
                obstacle_distances_m=[None if occupied.is_empty else occupied.distance(g) for g in obstacles],
                measured_from='楼栋外轮廓→包络边界/特殊障碍物外轮廓',
                rule_ref='包络包含 covers+1mm；具体退让见各约束面')


def envelope_utilization(envelope, footprints=(), spacing_bands=()):
    occupied = unary_union([*footprints, *spacing_bands]).intersection(envelope)
    return dict(disclaimer='方案示意，非报批',envelope_area_m2=envelope.area, occupied_area_m2=occupied.area,
                ratio=occupied.area/envelope.area if envelope.area else None,
                measured_from='楼栋基底外轮廓+间距带并集', rule_ref='v2 §8.4 包络利用率')


def max_empty_rect(envelope, occupied=(), north_angle_deg=0, resolution=40):
    """Largest empty component and conservative north-orthogonal inscribed rectangle.

    Exhaustive grid rectangles with interior columns accumulated by row. This is a
    resolution-limited lower bound, not a claim of continuous global optimality.
    Every returned rectangle is geometrically checked, including holes.
    """
    empty = envelope.difference(unary_union(list(occupied)))
    parts = list(empty.geoms) if empty.geom_type == 'MultiPolygon' else [empty]
    largest = max(parts, key=lambda p:p.area) if parts else Polygon()
    if empty.is_empty:
        return dict(empty=mapping(empty), largest_empty=mapping(largest), rectangle=mapping(Polygon()), area_m2=0., exact=False)
    g = to_north(empty, north_angle_deg)
    x0,y0,x1,y1 = g.bounds
    polygons=list(g.geoms) if g.geom_type=='MultiPolygon' else [g]
    rings=[ring for p in polygons if p.geom_type=='Polygon' for ring in [p.exterior,*p.interiors]]
    points=[xy for ring in rings for xy in ring.coords]
    orthogonal=all(abs(a[0]-b[0])<1e-8 or abs(a[1]-b[1])<1e-8 for ring in rings for a,b in zip(list(ring.coords),list(ring.coords)[1:]))
    exact=orthogonal and len(points)<=200
    if exact:
        xs=np.array(sorted({round(p[0],8) for p in points}));ys=np.array(sorted({round(p[1],8) for p in points}))
    else:
        xs=np.linspace(x0,x1,resolution+1); ys=np.linspace(y0,y1,resolution+1)
    nx=len(xs)-1;ny=len(ys)-1
    cell_tol=1e-7 if exact else 0
    grid=np.array([[covers_tol(g,box(xs[i],ys[j],xs[i+1],ys[j+1]),cell_tol) for i in range(nx)] for j in range(ny)])
    best=Polygon(); best_area=0
    for lo in range(ny):
        good=np.ones(nx,dtype=bool)
        for hi in range(lo,ny):
            good &= grid[hi]; start=0
            for end in range(nx+1):
                if end==nx or not good[end]:
                    if end>start:
                        candidate=box(xs[start],ys[lo],xs[end],ys[hi+1])
                        if candidate.area>best_area and covers_tol(g,candidate,cell_tol):
                            best=candidate;best_area=candidate.area
                    start=end+1
    return dict(empty=mapping(empty), largest_empty=mapping(largest), rectangle=mapping(to_world(best,north_angle_deg)),
                area_m2=best_area, north_angle_deg=north_angle_deg, exact=exact, resolution=resolution,
                method='正交多边形采用顶点网格精确枚举；其他形状采用网格内切下界，连续最大值未证明', rule_ref='v2 §8.4')
