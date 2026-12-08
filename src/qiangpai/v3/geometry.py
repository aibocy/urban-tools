import math
import re
from collections import Counter
from statistics import median
from shapely.geometry import Polygon, Point, LineString
from shapely.ops import unary_union


_CENTERLINE_RE = re.compile(
    r'(?:^|[_\-\s$/\\])(?:cl|center[\s_\-]?line|centre[\s_\-]?line)(?:$|[_\-\s$/\\])',
    re.IGNORECASE,
)


def is_road_centerline(layer=None, role=None):
    """Identify road centerlines from generic layer/role semantics."""
    for value in (role, layer):
        if not value:
            continue
        text = str(value).strip()
        if not text:
            continue
        if '中线' in text or '中心线' in text or '中轴线' in text:
            return True
        if _CENTERLINE_RE.search(text):
            return True
    return False


def _split_road_segments(segments, centerlines=None):
    edge_segments = []
    center_segments = []
    for item in segments:
        if len(item) == 2:
            edge_segments.append((item[0], item[1]))
            continue
        handle, line, meta = item[0], item[1], item[2]
        if isinstance(meta, dict):
            is_cl = meta.get('kind') == 'centerline' or is_road_centerline(
                meta.get('src_layer') or meta.get('layer'), meta.get('role')
            )
        else:
            is_cl = is_road_centerline(meta, meta)
        (center_segments if is_cl else edge_segments).append((handle, line))
    for item in centerlines or ():
        center_segments.append((item[0], item[1]))
    return edge_segments, center_segments


def edges(site):
    cs=list(site.exterior.coords)
    sign=1 if site.exterior.is_ccw else -1
    for i,(a,b) in enumerate(zip(cs,cs[1:])):
        length=math.dist(a,b)
        if length < 1e-8: raise ValueError('用地含零长边')
        t=((b[0]-a[0])/length,(b[1]-a[1])/length)
        yield dict(id=f'E{i}', a=a,b=b,t=t,n=(sign*t[1],-sign*t[0]),length=length,line=LineString([a,b]))

def shifted(p,n,d):
    return p[0]+n[0]*d,p[1]+n[1]*d

def inset(site, distances, edge_proxy=None):
    """Finite edge strips plus miter wedges at convex AND reflex corners."""
    es=list(edges(site)); cuts=[]
    if edge_proxy is not None:
        parents=list(edges(edge_proxy))
        distances=[distances[min(range(len(parents)),key=lambda i:parents[i]['line'].distance(e['line'].interpolate(.5,normalized=True)))] for e in es]
    for e,d in zip(es,distances):
        cuts.append(Polygon([e['a'],e['b'],shifted(e['b'],e['n'],-d),shifted(e['a'],e['n'],-d)]))
    for i,e in enumerate(es):
        prev=es[i-1]; p=e['a']; u=prev['t']; v=e['t']
        cross=u[0]*v[1]-u[1]*v[0]
        if abs(cross) <= 1e-10: continue
        a=shifted(p,prev['n'],-distances[i-1]); b=shifted(p,e['n'],-distances[i])
        k=((b[0]-a[0])*v[1]-(b[1]-a[1])*v[0])/cross
        q=(a[0]+k*u[0],a[1]+k*u[1])
        cuts.append(Polygon([p,a,q,b]).buffer(0))
    return site.difference(unary_union(cuts)).buffer(0)

def road_pairs(site, segments, blocks, adjacency=2., search=150., centerlines=None):
    edge_segments, center_segments = _split_road_segments(segments, centerlines)
    result = []
    cos_tol = math.cos(math.radians(5))

    def _ray_hits(e, p, ray, segs):
        hits = []
        for j, (handle, line) in enumerate(segs):
            a, b = line.coords[0], line.coords[-1]
            ll = line.length
            if ll < .01:
                continue
            dot = abs(((b[0] - a[0]) * e['t'][0] + (b[1] - a[1]) * e['t'][1]) / ll)
            if dot < cos_tol:
                continue
            hit = ray.intersection(line)
            if hit.geom_type != 'Point' or hit.is_empty:
                continue
            s = (hit.x - p.x) * e['n'][0] + (hit.y - p.y) * e['n'][1]
            if s >= -.01:
                hits.append((s, j, hit))
        hits.sort(key=lambda h: h[0])
        return hits

    for e in edges(site):
        groups = {}
        center_groups = {}
        for f in [i / 10 for i in range(1, 10)]:
            p = e['line'].interpolate(f, normalized=True)
            ray = LineString([shifted(p.coords[0], e['n'], -.01), shifted(p.coords[0], e['n'], search)])
            hits = _ray_hits(e, p, ray, edge_segments)
            for h1, h2 in zip(hits, hits[1:]):
                s, j, q = h1
                z, k, r = h2
                if edge_segments[j][0] == edge_segments[k][0] or not 1 <= z - s <= 100:
                    continue
                gap = LineString([q, r])
                if blocks and any(gap.intersection(b.buffer(-.02)).length > .02 for b in blocks):
                    continue
                # Perpendicular distance between the near line and far hit.
                width = edge_segments[j][1].distance(r)
                groups.setdefault((j, k), []).append((width, max(0, s)))
                break
            if center_segments and hits:
                center_hits = _ray_hits(e, p, ray, center_segments)
                if center_hits:
                    paired_cl = False
                    for idx, (s, j, q) in enumerate(hits):
                        near_handle = edge_segments[j][0]
                        next_edge_s = next(
                            (s2 for s2, j2, _ in hits[idx + 1:]
                             if edge_segments[j2][0] != near_handle and s2 > s + .01),
                            None,
                        )
                        for z, k, r in center_hits:
                            if z <= s:
                                continue
                            if next_edge_s is not None and z > next_edge_s - .01:
                                break
                            if near_handle == center_segments[k][0] or not .5 <= z - s <= 50:
                                continue
                            gap = LineString([q, r])
                            if blocks and any(gap.intersection(b.buffer(-.02)).length > .02 for b in blocks):
                                continue
                            # Fallback only: W = 2 * perpendicular distance from near edge to centerline.
                            width = 2.0 * edge_segments[j][1].distance(r)
                            center_groups.setdefault((j, k), []).append((width, max(0, s)))
                            paired_cl = True
                            break
                        if paired_cl:
                            break
        supported = [(median(x[1] for x in vals), key, vals) for key, vals in groups.items() if len(vals) >= 3]
        center_supported = [(median(x[1] for x in vals), key, vals) for key, vals in center_groups.items() if len(vals) >= 3]

        use_center = None
        if center_supported:
            c_gap, c_key, c_vals = min(center_supported)
            if not supported:
                use_center = (c_gap, c_key, c_vals)
            else:
                e_gap, _, _ = min(supported)
                edge_near_handles = {edge_segments[k[0]][0] for _, k, _ in supported}
                if c_gap <= adjacency < e_gap and edge_segments[c_key[0]][0] not in edge_near_handles:
                    use_center = (c_gap, c_key, c_vals)

        if use_center is not None:
            gap, key, vals = use_center
            result.append(dict(
                edge_id=e['id'],
                W_m=median(x[0] for x in vals),
                road_dist_m=gap,
                adjacent=gap <= adjacency,
                near=edge_segments[key[0]][1],
                far=None,
                pair=[edge_segments[key[0]][0]],
                centerline_handle=center_segments[key[1]][0],
                pair_mode='centerline_fallback',
                width_source='中线推算（兜底：仅近边+道路中线，W=2×近边至中线距离）',
                support=len(vals),
            ))
        elif supported:
            gap, key, vals = min(supported)
            result.append(dict(
                edge_id=e['id'],
                W_m=median(x[0] for x in vals),
                road_dist_m=gap,
                adjacent=gap <= adjacency,
                near=edge_segments[key[0]][1],
                far=edge_segments[key[1]][1],
                pair=[edge_segments[k][0] for k in key],
                pair_mode='edge_pair',
                width_source='道路边线配对',
                support=len(vals),
            ))
        else:
            result.append(dict(edge_id=e['id'], W_m=None, road_dist_m=None, adjacent=False, support=0))
    return result

def axis(poly):
    cs=list(poly.minimum_rotated_rectangle.exterior.coords)
    pairs=list(zip(cs,cs[1:])); a,b=max(pairs,key=lambda p:math.dist(*p))
    dx,dy=b[0]-a[0],b[1]-a[1]
    return 'NS' if abs(dx)>=abs(dy) else 'EW'

def normal_samples(site,poly,index):
    e=list(edges(site))[index]; values={}
    reach=math.hypot(site.bounds[2]-site.bounds[0],site.bounds[3]-site.bounds[1])*3
    for i in range(1,100):
        p=e['line'].interpolate(i/100,normalized=True)
        ray=LineString([p,shifted(p.coords[0],e['n'],-reach)])
        hit=ray.intersection(poly.boundary)
        if not hit.is_empty:values[i]=p.distance(hit)
    return values


def arc_inset(site, distances, edge_proxy, bulges, tolerance=.001):
    """Intersect inward offset lines/circles, retaining source edge ownership.

    The chord is used only to recover a bulge circle, never as its normal.
    No-arc inputs deliberately retain the established polygon inset behavior.
    Curves are sampled with a maximum sagitta of tolerance metres.
    """
    if not any(bulges):
        return inset(site, distances, edge_proxy)
    es=list(edges(edge_proxy)); sign=1 if site.exterior.is_ccw else -1
    curves=[]; active_edges=[]
    for e,d,b in zip(es,distances,bulges):
        if abs(b)<1e-12:
            curves.append(dict(kind='line',a=shifted(e['a'],e['n'],-d),t=e['t']))
        else:
            # Signed centre displacement from chord midpoint along its left normal.
            h=e['length']*(1-b*b)/(4*b)
            c=((e['a'][0]+e['b'][0])/2-e['t'][1]*h,
               (e['a'][1]+e['b'][1])/2+e['t'][0]*h)
            radius=math.dist(c,e['a'])-sign*math.copysign(d,b)
            if radius<=tolerance:
                # A convex fillet vanishes at its evolute; adjacent controls meet.
                continue
            angle=math.atan2(e['a'][1]-c[1],e['a'][0]-c[0])+2*math.atan(b)
            mid=(c[0]+radius*math.cos(angle),c[1]+radius*math.sin(angle))
            curves.append(dict(kind='circle',c=c,r=radius,b=b,mid=mid))
        active_edges.append(e)
    es=active_edges
    if len(curves)<3:
        return Polygon()

    def intersections(a,b):
        if a['kind']=='line' and b['kind']=='line':
            u,v=a['t'],b['t'];cross=u[0]*v[1]-u[1]*v[0]
            if abs(cross)<1e-12:
                if math.dist(a['a'],b['a'])<1e-8:return [a['a']]
                raise ValueError('平行相邻偏移线无唯一交点')
            delta=(b['a'][0]-a['a'][0],b['a'][1]-a['a'][1])
            k=(delta[0]*v[1]-delta[1]*v[0])/cross
            return [(a['a'][0]+k*u[0],a['a'][1]+k*u[1])]
        if a['kind']=='circle' and b['kind']=='circle':
            c,d=a['c'],b['c'];length=math.dist(c,d)
            if length<1e-12:raise ValueError('同心相邻偏移圆无法唯一交切')
            x=(a['r']**2-b['r']**2+length**2)/(2*length)
            h2=a['r']**2-x*x
            if h2< -1e-8:raise ValueError('相邻偏移圆无交点')
            ux,uy=(d[0]-c[0])/length,(d[1]-c[1])/length
            h=math.sqrt(max(0,h2))
            return [(c[0]+x*ux-h*uy,c[1]+x*uy+h*ux),
                    (c[0]+x*ux+h*uy,c[1]+x*uy-h*ux)]
        line,circle=(a,b) if a['kind']=='line' else (b,a)
        p,t,c,r=line['a'],line['t'],circle['c'],circle['r']
        k=(c[0]-p[0])*t[0]+(c[1]-p[1])*t[1]
        foot=(p[0]+k*t[0],p[1]+k*t[1]);h2=r*r-math.dist(foot,c)**2
        if h2< -1e-8:raise ValueError('相邻偏移线与圆无交点')
        h=math.sqrt(max(0,h2))
        return [(foot[0]+h*t[0],foot[1]+h*t[1]),(foot[0]-h*t[0],foot[1]-h*t[1])]

    joins=[]
    for i,curve in enumerate(curves):
        previous=curves[i-1]
        # A tangent line has two equally near roots after unequal offsets.
        # Select the root on the retained arc, towards its source midpoint.
        target=curve.get('mid',previous.get('mid',es[i]['a']))
        try:
            candidates=intersections(previous,curve)
        except ValueError:
            # Unequal offsets can leave disjoint supports. Retain the existing
            # finite-strip convention for this topology rather than invent a root.
            return inset(site,distances,edge_proxy)
        joins.append(min(candidates,key=lambda p:math.dist(p,target)))
    points=[]
    for i,curve in enumerate(curves):
        a,b=joins[i],joins[(i+1)%len(joins)]
        points.append(a)
        if curve['kind']=='circle':
            c,r=curve['c'],curve['r']
            start=math.atan2(a[1]-c[1],a[0]-c[0]);end=math.atan2(b[1]-c[1],b[0]-c[0])
            sweep=(end-start)%(2*math.pi) if curve['b']>0 else -((start-end)%(2*math.pi))
            steps=max(1,math.ceil(abs(sweep)/(2*math.acos(max(-1,1-tolerance/r)))))
            points.extend((c[0]+r*math.cos(start+sweep*j/steps),c[1]+r*math.sin(start+sweep*j/steps)) for j in range(1,steps))
    return Polygon(points).buffer(0).intersection(site).buffer(0)
