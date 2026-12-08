"""Native CAD partition discovery and deterministic seam allocation."""
import json
import math
from pathlib import Path
from shapely.geometry import shape, Point, MultiPoint, LineString
from shapely.affinity import scale
from shapely.ops import unary_union, nearest_points
from shapely import voronoi_polygons
from qiangpai.v2.health.overlay import covers_tol
from qiangpai.layout.geometry import classify
from .registration import apply, IngestError
from .heights import resolve


def polygonal(g):
    if g.geom_type=='Polygon':return g
    return unary_union([polygonal(v) for v in getattr(g,'geoms',[]) if v.area>0])


def designated_splits(records, specification, transform, texts, site):
    parent=next(r for r in records if r['src_handle']==specification['parent_handle'] and r['role']=='neighbor_bldg')
    factor=specification['unit_factor']
    raw_transform=dict(transform,t=[v/factor for v in transform['t']])
    inputs=specification.get('features') or json.loads(Path(specification['path']).read_text())['features']
    pieces=[];metrics=[];references=[]
    for f in inputs:
        p=f['properties'];raw=shape(f['geometry'])
        # Registration in drawing units first, then conversion into metres.
        reference=scale(apply(raw,raw_transform),factor,factor,origin=(0,0))
        references.append(reference)
        g=polygonal(reference.intersection(parent['geom']))
        evidence=[t for t in texts if covers_tol(g,Point(t['position']))]
        r=dict(parent,geom=g,src_handle=p['sub_handle'],parent_handle=parent['src_handle'],group=False)
        r.update(resolve(evidence,site['conservative_height_by_band'][site['unknown_height_band']]))
        r.update(height_hn_m=p['Hn_m'],height_hx_m=p.get('Hx_m'),height_for_spacing_m=p['Hn_m'],
                 height_for_aviation_m=max(p['Hn_m'],r['height_for_aviation_m']),height_status='known',height_source='Hn',
                 height_floors=p.get('floors',specification['floors_by_form'][p['form']]),height_conflict=False,
                 height_note='用户指认邻栋切分；自身Hn；非标准轮廓图层，疑义可用',
                 subdivision_form=p['form'],subdivision_evidence=dict(path=specification['path'],layer=specification['source_layer'],
                 handle=p['sub_handle'],annotation_handles=[t.get('handle') for t in evidence],source=specification['evidence']),
                 subdivision_warnings=['分区线非标准轮廓图层', '取与母轮廓交集'],
                 protrusion_ratio=reference.difference(parent['geom']).area/reference.area)
        from .uses import annotation_use
        r.update(annotation_use(evidence))
        pieces.append(r)
        original=next((r['geom'] for r in records if r['src_handle']==p['sub_handle'] and r['role'] in ('partition_outline','partition_candidate')),None)
        original_metrics=dict(original_partition_protrusion_ratio=original.difference(parent['geom']).area/original.area,
                              original_intersection_area_m2=original.intersection(parent['geom']).area,
                              original_vs_reference_hausdorff_m=original.intersection(parent['geom']).hausdorff_distance(reference),
                              original_layer=next(r['src_layer'] for r in records if r['src_handle']==p['sub_handle'] and r['role'] in ('partition_outline','partition_candidate'))) if original is not None else {}
        metrics.append(dict(**original_metrics,handle=p['sub_handle'],reference_area_m2=reference.area,clipped_area_m2=g.area,
                            clipped_hausdorff_m=g.hausdorff_distance(reference),protrusion_ratio=r['protrusion_ratio']))
    # Low podium takes precedence over enclosing residential subdivisions.
    podium=unary_union([r['geom'] for r in pieces if r['subdivision_form']=='podium'])
    towers=[r for r in pieces if r['subdivision_form']!='podium']
    occupied=podium
    for r in towers:
        r['geom']=polygonal(r['geom'].difference(occupied))
        occupied=occupied.union(r['geom'])
        r['tower_body']=max(r['geom'].geoms,key=lambda g:g.area) if hasattr(r['geom'],'geoms') else r['geom']
    gaps=parent['geom'].difference(unary_union([r['geom'] for r in pieces]))
    # A connected seam can touch several towers: partition it instead of
    # assigning its whole length from one centroid. Voronoi generators sample
    # the original tower boundaries; heights on every seam remain the maximum.
    seeds={}
    sample=specification.get('gap_boundary_sample_m',.1)
    for r in towers:
        boundary=r['geom'].boundary.segmentize(sample)
        lines=list(boundary.geoms) if hasattr(boundary,'geoms') else [boundary]
        for line in lines:
            for xy in line.coords:seeds.setdefault(tuple(round(v,7) for v in xy),r['src_handle'])
    # Deterministic micron perturbation of sampling sites avoids GEOS
    # cocircular degeneracies; original CAD/output polygons are never moved.
    points=MultiPoint([(x+1e-6*math.sin(i),y+1e-6*math.cos(i)) for i,(x,y) in enumerate(seeds)])
    cells=voronoi_polygons(points,extend_to=parent['geom'].envelope,ordered=True)
    assigned={r['src_handle']:[] for r in towers};allocations=[]
    for (xy,owner),cell in zip(seeds.items(),cells.geoms):
        part=polygonal(gaps.intersection(cell))
        if part.area>0:assigned[owner].append(part)
    total_parts=[part for parts in assigned.values() for part in parts]
    if sum(part.area for part in total_parts)-unary_union(total_parts).area>1e-6:
        raise IngestError('SPLIT_GAP_OVERLAP','就近分片有重叠，拒绝静默合并')
    for r in towers:
        part=unary_union(assigned[r['src_handle']])
        r['geom']=r['geom'].union(part)
        allocations.append(dict(handle=r['src_handle'],area_m2=part.area,height_m=r['height_for_spacing_m']))
    # Floating-point fragments at cell boundaries must also remain covered.
    residual=parent['geom'].difference(unary_union([r['geom'] for r in pieces]))
    if not residual.is_empty:
        parts=list(residual.geoms) if hasattr(residual,'geoms') else [residual]
        for part in parts:
            if part.area==0:continue
            part=polygonal(part)
            r=min(towers,key=lambda r:part.representative_point().distance(r['geom']))
            r['geom']=r['geom'].union(part)
    # Voronoi boundary samples may allocate a detached seam speck to a
    # farther owner. Reassign every detached piece to its nearest main body.
    detached=[]
    for r in towers:
        geom=polygonal(r['geom'])
        parts=sorted(geom.geoms,key=lambda v:-v.area) if hasattr(geom,'geoms') else [geom]
        r['geom']=parts[0]
        detached.extend((r,part) for part in parts[1:])
    for previous,part in sorted(detached,key=lambda item:-item[1].area):
        owner=min(towers,key=lambda r:(part.distance(r['geom']),r['src_handle']))
        owner['geom']=owner['geom'].union(part)
        owner['height_for_spacing_m']=max(owner['height_for_spacing_m'],previous['height_for_spacing_m'])
    for r,m,reference in zip(pieces,metrics,references):
        original=next((v['geom'] for v in records if v['src_handle']==r['src_handle'] and v['role'] in ('partition_outline','partition_candidate')),None)
        if original is not None:
            native=original.intersection(parent['geom'])
            if r['subdivision_form']!='podium':native=native.difference(podium)
            m.update(original_without_podium_area_m2=native.area,original_without_podium_hausdorff_m=native.hausdorff_distance(reference))
        g=polygonal(r['geom'])
        if g.geom_type!='Polygon':
            parts=sorted(g.geoms,key=lambda v:-v.area);joined=parts[0]
            for part in parts[1:]:
                distance=joined.distance(part)
                if distance>.1:raise IngestError('SPLIT_DISCONNECTED',f"{r['src_handle']} 分区碎片距主体 {distance}m 面积{part.area}㎡")
                a,b=nearest_points(joined,part)
                joined=unary_union([joined,part,LineString([a,b]).buffer(1e-7)])
            g=polygonal(joined)
        if g.geom_type!='Polygon':raise IngestError('SPLIT_DISCONNECTED','分区无法合成单一Polygon')
        r['geom']=g
        r.update(area_m2=g.area,vertices_m=list(g.exterior.coords)[:-1] if g.geom_type=='Polygon' else [])
        from qiangpai.v2.site.spacing import rectangle_sides
        body=r.pop('tower_body',g)
        width,depth=rectangle_sides(body)
        c=classify(dict(width=width,depth=depth),r['height_for_spacing_m'],r['height_floors'],0)
        c.update(rectangle_long_m=width,rectangle_short_m=depth,evidence='扣除嵌套裙房后最小外接矩形')
        r['spacing_classification']=c
        m.update(final_area_m2=g.area,final_hausdorff_m=g.hausdorff_distance(reference),classification=c)
    parent['group']=True
    parent['subdivision_source']='用户指认外部切分；母轮廓仅追溯，不重复参与间距'
    records.extend(pieces)
    return dict(parent_handle=parent['src_handle'],source='用户指认邻栋切分',metrics=metrics,gaps_m2=gaps.area,
                gap_allocations=allocations,gap_boundary_sample_m=sample,coverage_difference_m2=parent['geom'].symmetric_difference(unary_union([r['geom'] for r in pieces])).area)


def automatic_splits(records,texts,site):
    """Discover independent complete annotation groups on native closed CAD lines."""
    from shapely.geometry import mapping
    from shapely.strtree import STRtree
    text_points=[Point(t['position']) for t in texts]
    index=STRtree(text_points)
    reviews=[]
    parents=[r for r in records if r['role']=='neighbor_bldg' and not r.get('duplicate_of') and not r.get('group')]
    for parent in parents:
        candidates=[]
        for r in records:
            if r['role'] not in ('partition_outline','partition_candidate') or r['src_layer']==parent['src_layer'] or r['geom'].geom_type!='Polygon':continue
            g=r['geom'].intersection(parent['geom'])
            if g.area<=0 or g.area>=parent['geom'].area:continue
            evidence=[texts[int(i)] for i in index.query(g.buffer(.001)) if covers_tol(g,text_points[int(i)])]
            h=resolve(evidence,site['conservative_height_by_band'][site['unknown_height_band']])
            import re
            uses=[t for t in evidence if re.search('住宅|酒店|大堂|商业|裙房',t['text'])]
            primary_uses=[t for t in uses if not re.search('大堂|裙房',t['text'])]
            if h['height_source'] not in ('Hn','H') or len(primary_uses)>1 or not uses or not h['height_floors']:continue
            candidates.append((r,h))
        # Duplicate enclosing survey lines describing the same annotation
        # group are not separate buildings. Keep the smallest supported line.
        by_group={}
        for r,h in sorted(candidates,key=lambda rh:rh[0]['geom'].area):
            key=tuple(t.get('handle') for t in h['raw_annotations'] if re.search('住宅|酒店|大堂|商业|裙房',t['text']))
            by_group.setdefault(key,(r,h))
        candidates=list(by_group.values())
        # Independent high partitions must each have a complete group; nested
        # low partitions alone never justify splitting a whole building.
        if len(candidates)<2:continue
        podium_handles={r['src_handle'] for r,h in candidates if any(other is not r and oh['height_for_spacing_m']>h['height_for_spacing_m'] and covers_tol(other['geom'],r['geom']) for other,oh in candidates)}
        towers=[r for r,h in candidates if r['src_handle'] not in podium_handles]
        if len(towers)<2:continue
        if any(a['geom'].buffer(-.1).intersection(b['geom'].buffer(-.1)).intersection(parent['geom']).area>.001 for i,a in enumerate(towers) for b in towers[i+1:]):continue
        if unary_union([r['geom'] for r,h in candidates]).intersection(parent['geom']).area<parent['geom'].area*.9:continue
        fs=[]
        for r,h in candidates:
            fs.append(dict(geometry=mapping(r['geom']),properties=dict(sub_handle=r['src_handle'],Hn_m=h['height_for_spacing_m'],Hx_m=h['height_hx_m'],floors=h['height_floors'],form='podium' if r['src_handle'] in podium_handles else 'tower')))
        spec=dict(parent_handle=parent['src_handle'],unit_factor=1,features=fs,path='CAD自动发现（非外部切分）',source_layer=';'.join(sorted({r['src_layer'] for r,h in candidates})),evidence='原生闭合线与完整高度/用途标注组',floors_by_form={'tower':max(h['height_floors'] for r,h in candidates),'podium':min(h['height_floors'] for r,h in candidates)})
        review=designated_splits(records,spec,dict(scale=1,R=[[1,0],[0,1]],t=[0,0]),texts,site)
        review['source']='CAD自动分区'
        parent['subdivision_source']='CAD自动分区；母轮廓仅追溯'
        for r in records:
            if r.get('parent_handle')==parent['src_handle']:r['height_note']='自动闭合线分区；自身高度；分区线不在主体轮廓图层'
        reviews.append(review)
    return reviews
