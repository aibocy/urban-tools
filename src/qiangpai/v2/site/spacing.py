"""Project independent pair cells and directional outside-wall exclusion sectors.

Rows use receiver orientation; columns use blocker orientation and facing
exterior projection. South/east blocks north/west; boundary pairs evaluate both cells.
"""
import math
from shapely.geometry import shape, Polygon
from qiangpai.layout.geometry import classify
from qiangpai.v3.rules import spacing


def rectangle_sides(g):
    coords=list(g.minimum_rotated_rectangle.exterior.coords)
    lengths=[math.dist(a,b) for a,b in zip(coords,coords[1:])]
    return max(lengths),min(lengths)


def rectangle_angle(g):
    coords=list(g.minimum_rotated_rectangle.exterior.coords)
    a,b=max(zip(coords,coords[1:]),key=lambda ab:math.dist(*ab))
    return math.degrees(math.atan2(b[1]-a[1],b[0]-a[0]))


def orientation(g):
    """Long-axis bearing clockwise from north, modulo 180; NS includes 45°."""
    angle=rectangle_angle(g)%180
    bearing=(90-angle)%180
    ns=45-1e-8 <= bearing <= 135+1e-8
    long,short=rectangle_sides(g)
    return dict(orientation='南北向' if ns else '东西向', azimuth_deg=bearing,
                near_square=abs(long-short)<=.01*long)


def relative_directions(receiver, blocker):
    """Centroid bearing clockwise from north; boundary evaluates both cells.

    North/west reverse the shielding order under article 55(10).
    """
    dx=blocker.centroid.x-receiver.centroid.x
    dy=blocker.centroid.y-receiver.centroid.y
    angle=math.degrees(math.atan2(dx,dy))%360
    centers={'N':0,'E':90,'S':180,'W':270}
    dirs=[k for k,a in centers.items() if abs((angle-a+180)%360-180)<=45+1e-8]
    return angle,dirs


def projection_directions(receiver, blocker, overlap_threshold_m=.05):
    """Exterior projection in already north-corrected coordinates; bearing is reference."""
    x,y,xx,yy=receiver.bounds;a,b,c,d=blocker.bounds
    ox=max(0.,min(xx,c)-max(x,a));oy=max(0.,min(yy,d)-max(y,b))
    south='S' if blocker.centroid.y<receiver.centroid.y else 'N'
    east='E' if blocker.centroid.x>receiver.centroid.x else 'W'
    if overlap_threshold_m < 0:raise ValueError('投影容差必须非负')
    # Disjoint projections have no overlap; touching and small positive overlaps
    # are boundary cases. A distant disjoint axis does not negate a facing axis.
    raw_x=min(xx,c)-max(x,a);raw_y=min(yy,d)-max(y,b)
    boundary=any(0 <= value <= overlap_threshold_m+1e-9 for value in (raw_x,raw_y))
    ambiguous=boundary or (ox>overlap_threshold_m)==(oy>overlap_threshold_m)
    directions=[south,east] if ambiguous else [south] if ox>overlap_threshold_m else [east]
    labels={'S':'南侧','N':'北侧','E':'东侧','W':'西侧'}
    basis=('边界情形：两列取严' if boundary else '口径假设（原表示意图缺失，待 hua huo 确认/对照官方 PDF）' if ambiguous
           else '正对优先：外轮廓投影重叠，'+labels[directions[0]])
    return directions,dict(x_projection_overlap_m=ox,y_projection_overlap_m=oy,position_basis=basis,
                           boundary_case=boundary,projection_overlap_threshold_m=overlap_threshold_m)



def classification(neighbor):
    g=shape(neighbor['geom']) if 'geom' in neighbor else None
    width,depth=rectangle_sides(g) if g is not None else (1.,1.)
    h=neighbor['height_for_spacing_m'];floors=neighbor.get('height_floors')
    if floors is None:floors=math.ceil(h/3.)
    classification_floors=(10 if h>24 else 1) if neighbor.get('use')=='nonresidential' else floors
    c=classify(dict(width=width,depth=depth),h,classification_floors,rectangle_angle(g) if g is not None else 0)
    c.update(rectangle_long_m=width,rectangle_short_m=depth)
    c.update(orientation(g) if g is not None else dict(orientation='南北向',azimuth_deg=90.,near_square=False))
    c['evidence']='扣嵌套裙房后的最小外接矩形长短边；自身长边方位定朝向；表注超尺寸按板式长边'
    return c


def spacing_cell(neighbor, proposed_height, form, district='other', sector='S', proposed_classification=None, authorized=False, parcel_id=None, proposed_use='residential'):
    """sector names the neighbour's location relative to proposed building.

    Form is effective table form after art.55/table notes, not a unit-type name.
    Orientation of proposed slab is north/south, an explicit P1 scenario.
    """
    if sector not in ('S','N','E','W'):raise ValueError('方位须S/N/E/W')
    nc=classification(neighbor);high=proposed_height/3>=10
    pc=proposed_classification or dict(row=4 if high and form=='tower' else 2 if high else 0,
                                    col=8 if high and form=='tower' else 4 if high else 0,
                                    orientation='南北向',azimuth_deg=90.,near_square=form=='tower')
    neighbor_blocks=sector in ('S','E')
    blocker,receiver=(nc,pc) if neighbor_blocks else (pc,nc)
    # The receiver's own orientation fixes the row. The blocker's own
    # orientation fixes its column group; location selects only south/east.
    row=receiver['row']
    h=neighbor['height_for_spacing_m'] if neighbor_blocks else proposed_height
    # 被遮挡侧用途决定附表五（居住）/附表六（普通民用非居住）。邻栋在南/东遮挡拟建时，被遮挡侧是拟建建筑。
    use=(proposed_use or 'residential') if neighbor_blocks else neighbor.get('use','residential')
    col=blocker['col']+(sector in ('E','W'))
    value,cite,formula=spacing(use,row,col,h,district,authorized,parcel_id)
    if use=='residential' and district=='other' and row==0 and col==8:
        value=min(24+.5*(h-30),50)
        formula=f'min(24+0.5×({h}−30),50)；原文如此（官方附件已核，见 notes/img/fb5_2_official_*.png）' 
    return dict(L_m=value,rule_ref=cite,formula=formula,H1_m=h,row=row,column=chr(65+col),
                order='邻栋遮挡拟建' if neighbor_blocks else '拟建遮挡邻栋',blocked=value is None,
                sector=sector,receiver_orientation=receiver.get('orientation'),receiver_azimuth_deg=receiver.get('azimuth_deg'),
                blocker_orientation=blocker.get('orientation'),blocker_azimuth_deg=blocker.get('azimuth_deg'),
                relative_position={'S':'南侧','N':'北侧','E':'东侧','W':'西侧'}[sector],
                direction_basis='第五十五条（九）朝向、（十）遮挡：南/东为遮挡方；北/西交换遮挡与被遮挡；行列由各自朝向独立确定',
                neighbor_classification=nc)


def directional_exclusions(geometry,cells,domain,buffer,north_angle_deg=0):
    # Repeated orientation/default runs reuse immutable source geometry and cells.
    import json
    return iter(_cached_exclusions(geometry.wkb,json.dumps(cells,sort_keys=True),domain.wkb,buffer,north_angle_deg))


from functools import lru_cache

@lru_cache(maxsize=512)
def _cached_exclusions(geometry_wkb,cells_json,domain_wkb,buffer,north_angle_deg):
    import json
    from shapely import from_wkb
    return tuple(_directional_exclusions(from_wkb(geometry_wkb),json.loads(cells_json),from_wkb(domain_wkb),buffer,north_angle_deg))


FACING_MAX_DEG=45.0      # 外法向与「指向用地」方向的夹角上限：只取朝向用地的遮挡面
CORNER_SIDE_MAX_DEG=90.0 # 与遮挡面相邻的侧墙，其外法向夹角不超过此值时，用尖角（斜接）补足转角
CLUSTER_NORMAL_DEG=8.0   # 相近朝向的遮挡面合并为同一条轴


def _normal_angle(n):
    return math.degrees(math.atan2(n[1],n[0]))%360


def _angle_gap(a,b):
    d=abs(a-b)%360
    return min(d,360-d)


def _ring_edges(part,domain,cells):
    """Exterior edges of one neighbour part (north-corrected coords) with outward normal and facing angle."""
    from shapely.geometry import Point
    from shapely.geometry.polygon import orient
    from shapely.ops import nearest_points
    ring=list(orient(part,sign=1).exterior.coords)[:-1]
    out=[]
    for i in range(len(ring)):
        s=ring[i];e=ring[(i+1)%len(ring)]
        dx,dy=e[0]-s[0],e[1]-s[1]
        length=math.hypot(dx,dy)
        if length<1e-8:
            out.append(None);continue
        nx,ny=dy/length,-dx/length
        mid=Point((s[0]+e[0])/2,(s[1]+e[1])/2)
        if domain.covers(mid):
            face=0.0   # 邻栋在用地内：各边都朝向用地
        else:
            _,p2=nearest_points(mid,domain.boundary)
            vx,vy=p2.x-mid.x,p2.y-mid.y
            vl=math.hypot(vx,vy)
            face=0.0 if vl<1e-9 else math.degrees(math.acos(max(-1.,min(1.,(nx*vx+ny*vy)/vl))))
        directions=[]
        if abs(ny)>=abs(nx)-1e-8:directions.append('N' if ny<0 else 'S')
        if abs(nx)>=abs(ny)-1e-8:directions.append('W' if nx>0 else 'E')
        chosen=max((cells[k] for k in directions),key=lambda q:float('inf') if q['blocked'] else (q['L_m'] or 0))
        out.append(dict(pts=(tuple(s),tuple(e)),n=(nx,ny),face=face,directions=tuple(directions),cell=chosen,
                        L=chosen['L_m'],blocked=bool(chosen['blocked'])))
    return out


def _reach(domain):
    x0,y0,x1,y1=domain.bounds
    return math.hypot(x1-x0,y1-y0)+1.0


def cluster_facing_edges(records,tol=CLUSTER_NORMAL_DEG):
    """Group site-facing occluding edges with similar outward normals across buildings.

    Each cluster uses the edge nearest to the site as its axis (direction), and the
    most constraining offset (edge position + L) as the parallel 退距 line.
    Lateral span = tangent extent of all edges in the cluster, so gaps between
    buildings in one row are bridged by one straight parallel line.
    """
    clusters=[]
    for r in sorted(records,key=lambda r:r.get('dist_site',0)):
        a=_normal_angle(r['n'])
        for cl in clusters:
            if _angle_gap(a,cl['angle'])<=tol:
                cl['items'].append(r);break
        else:
            clusters.append(dict(angle=a,items=[r]))
    out=[]
    for cl in clusters:
        axis=min(cl['items'],key=lambda r:(r.get('dist_site',0),-r.get('length',0)))
        n=tuple(axis['n']);tx,ty=-n[1],n[0]
        best=-1e18;gov=None;tvals=[];inner=[]
        for r in cl['items']:
            val=max(n[0]*p[0]+n[1]*p[1] for p in r['pts'])
            Lv=r.get('reach',1e6) if r['blocked'] else (r['L'] or 0)
            if val+Lv>best:best=val+Lv;gov=r
            for p in r['pts']:
                tvals.append(tx*p[0]+ty*p[1]);inner.append(n[0]*p[0]+n[1]*p[1])
        out.append(dict(n=n,t=(tx,ty),c_outer=best,gov=gov,axis=axis,t0=min(tvals),t1=max(tvals),
                        c_inner=min(inner)-1.0,items=cl['items']))
    return out


def cluster_strip(cl):
    """Straight strip between just behind the occluding edges and the parallel offset line; flat ends."""
    n=cl['n'];tx,ty=cl['t']
    def pt(u,tt):return (n[0]*u+tx*tt,n[1]*u+ty*tt)
    return Polygon([pt(cl['c_inner'],cl['t0']),pt(cl['c_inner'],cl['t1']),pt(cl['c_outer'],cl['t1']),pt(cl['c_outer'],cl['t0'])])


def _corner_patch(a,b,reach):
    """Sharp (mitred) corner where a site-facing occluding edge meets a side wall.

    Parallelogram {v + s*n_a + t*n_b : 0<=s<=L_a, 0<=t<=L_b} bounded by the two
    parallel offset lines, which meet at a sharp corner instead of a round cap.
    """
    v=a['pts'][1]
    n1=a['n'];n2=b['n']
    L1=reach if a['blocked'] else (a['L'] or 0)
    L2=reach if b['blocked'] else (b['L'] or 0)
    det=n1[0]*n2[1]-n1[1]*n2[0]
    if abs(det)<1e-6 or L1<=0 or L2<=0:return None
    def solve(c1,c2):
        r1=c1+n1[0]*v[0]+n1[1]*v[1]
        r2=c2+n2[0]*v[0]+n2[1]*v[1]
        return ((r1*n2[1]-n1[1]*r2)/det,(n1[0]*r2-r1*n2[0])/det)
    poly=Polygon([solve(0,0),solve(L1,0),solve(L1,L2),solve(0,L2)])
    if not poly.is_valid:poly=poly.buffer(0)
    return poly


def neighbor_edge_records(geometry,cells,domain,north_angle_deg=0):
    """Site-facing occluding edges and sharp corner patches of one neighbour, in world coords."""
    from qiangpai.layout.north import to_north,to_world
    from shapely.geometry import LineString
    g=to_north(geometry,north_angle_deg)
    dom=to_north(domain,north_angle_deg)
    reach=_reach(dom)
    parts=[p for p in (list(g.geoms) if g.geom_type=='MultiPolygon' else [g]) if p.geom_type=='Polygon']
    facing=[];corners=[]
    for part in parts:
        edges=_ring_edges(part,dom,cells)
        n=len(edges)
        for i,e in enumerate(edges):
            if e is None or e['face']>FACING_MAX_DEG:continue
            seg=LineString(e['pts'])
            facing.append(dict(pts=[list(p) for p in e['pts']],n=list(e['n']),L=e['L'],blocked=e['blocked'],
                               directions=list(e['directions']),cell=e['cell'],length=seg.length,
                               dist_site=seg.distance(dom),reach=reach))
        for i in range(n):
            a=edges[i];b=edges[(i+1)%n]
            if a is None or b is None:continue
            fa=a['face']<=FACING_MAX_DEG;fb=b['face']<=FACING_MAX_DEG
            if fa==fb:continue
            side=b if fa else a
            if side['face']>CORNER_SIDE_MAX_DEG:continue
            patch=_corner_patch(a,b,reach)
            if patch is None or patch.is_empty:continue
            patch=patch.intersection(dom)
            if patch.is_empty:continue
            corners.append((to_world(patch,north_angle_deg),a if fa else b))
    if north_angle_deg:
        from shapely.geometry import Point
        for r in facing:
            r['pts']=[list(to_world(Point(p),north_angle_deg).coords[0]) for p in r['pts']]
            nv=to_world(LineString([(0,0),tuple(r['n'])]),north_angle_deg)
            (x0,y0),(x1,y1)=list(nv.coords)
            r['n']=[x1-x0,y1-y0]
    return facing,corners


def merged_facing_strips(records,domain):
    """Cross-building merge: one straight parallel strip per cluster of similar-orientation occluding edges."""
    out=[]
    for cl in cluster_facing_edges(records):
        poly=cluster_strip(cl).intersection(domain)
        if poly.is_empty:continue
        out.append((poly,cl))
    return out


def _directional_exclusions(geometry,cells,domain,buffer,north_angle_deg=0):
    """M1 neighbour exclusion (退距): straight parallel offsets from site-facing occluding edges.

    Rule: the occluding face of the neighbour that is nearest to the site is the
    axis; a line parallel to it at the rule spacing L bounds the 退距 range.
    - Only exterior walls whose outward normal points toward the site (<=45°) are
      occluding faces. Side walls (≈90°) are not used, so their round buffer caps
      no longer scallop the buildable edge.
    - No ``buffer``: the strip is straight, between just behind the wall and the
      parallel line at exact perpendicular distance L, with flat ends.
    - Where a facing edge meets a side wall, a sharp mitred corner patch is added.
    - Similar-orientation edges are merged (also across buildings, see
      ``merged_facing_strips`` in assemble) into one axis = nearest edge.
    The ``buffer`` argument is kept for call compatibility and is not used.
    """
    from shapely.ops import unary_union
    facing,corners=neighbor_edge_records(geometry,cells,domain,north_angle_deg)
    for poly,cl in merged_facing_strips(facing,domain):
        gov=cl['gov']
        segs=[r['pts'] for r in cl['items']]
        yield poly,dict(gov['cell'],sector='facade',directional_cells=cells,
            adjacent_directions=list(gov['directions']),facade_segments=segs,
            facing_edge_records=[{k:r[k] for k in ('pts','n','L','blocked','directions','length','dist_site','reach','cell')} for r in cl['items']],
            position_basis='朝向用地的遮挡面：以最靠近用地的遮挡边为轴，作平行偏移 L 的直边条带（平端，无圆头）；相近朝向合并为一条轴')
    groups={}
    for patch,edge in corners:
        key=tuple(edge['directions'])
        groups.setdefault(key,dict(cell=edge['cell'],polys=[]))['polys'].append(patch)
    for key,grp in groups.items():
        yield unary_union(grp['polys']),dict(grp['cell'],sector='facade',directional_cells=cells,
            adjacent_directions=list(key),facade_segments=[],facing_edge_records=[],corner_patch=True,
            position_basis='遮挡面与侧墙转角：两条平行偏移线尖角相交（斜接），不用圆头')


def check_columns(cell):
    def describe(prefix):
        return f"{cell.get(prefix+'_orientation')} / {cell.get(prefix+'_azimuth_deg')}°"
    return {'被遮挡楼朝向+方位角':describe('receiver'),
            '遮挡楼朝向+方位角':describe('blocker'),
            '相对方位（角度+南/东）':f"{cell.get('relative_azimuth_deg')}° / {cell['relative_position']}；正北0°顺时针；北向已校正；dx={cell.get('relative_dx_m','M1无实楼形心')}m，dy={cell.get('relative_dy_m','M1无实楼形心')}m",
            '推出列码':cell['column'], 'x向投影重叠长度':cell.get('x_projection_overlap_m'), 'y向投影重叠长度':cell.get('y_projection_overlap_m'), '方位判据':cell.get('position_basis'), 'boundary_case':cell.get('boundary_case',False)}
