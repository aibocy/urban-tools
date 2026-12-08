"""Read-only CAD reference audit. Open linework is never closed artificially."""
import math
from collections import Counter
import ezdxf
from ezdxf import path
from ezdxf.disassemble import recursive_decompose
from shapely.geometry import Point, LineString, Polygon
from shapely.ops import unary_union, polygonize

REFERENCE_LAYERS = {10:'退距要求$裙房退距线',24:'退距要求$多层退距线',40:'退距要求$高层退距线'}

def geometry(e):
    try:
        pts=[(p.x,p.y) for p in path.make_path(e).flattening(.01)]
        return LineString(pts) if len(pts)>1 else None
    except (TypeError,ValueError,AttributeError):
        return None

def audit(dxf,site,neighbors,roads,reference_config=None):
    reference_config=reference_config or {}
    doc=ezdxf.readfile(dxf); entities=[]; texts=[]; geometries={}; dims=[]
    # Preserve source handles, including the parent DIMENSION/INSERT of virtual entities.
    for parent in doc.modelspace():
        children=list(recursive_decompose([parent]))
        for index,e in enumerate(children):
            layer=e.dxf.layer
            if layer not in (*REFERENCE_LAYERS.values(),'退距要求$标注'):continue
            handle=e.dxf.get('handle') or f'{parent.dxf.handle}:virtual:{index}'
            g=geometry(e);typ=e.dxftype();text=''
            if typ in ('TEXT','MTEXT'):
                text=e.plain_text() if typ=='MTEXT' else e.dxf.text
                pt=Point(tuple(e.dxf.insert)[:2]);texts.append((pt,text,handle))
            else:pt=g.representative_point() if g is not None else None
            closed=g is not None and g.is_ring
            entities.append(dict(handle=handle,parent_handle=parent.dxf.handle,layer=layer,type=typ,
                closed=closed,vertices=list(g.coords) if g is not None else [],vertex_count=len(g.coords) if g is not None else 0,
                length_m=g.length if g is not None else None,text=text,nearby_annotations=[],
                inferred_height=next((f'H{h}' for h,l in REFERENCE_LAYERS.items() if l==layer),'标注'),
                direction='未知',comparison_scope='局部重叠范围' if g is not None else '文字证据',
                starting_candidates=[],integrity='完整闭合面' if closed else '局部开口线' if g is not None else '标注'))
            if g is not None:geometries[handle]=g
        if parent.dxftype()=='DIMENSION' and parent.dxf.layer=='退距要求$标注':
            entities.append(dict(handle=parent.dxf.handle,parent_handle=parent.dxf.handle,layer=parent.dxf.layer,type='DIMENSION',closed=False,vertices=[],vertex_count=0,length_m=parent.dxf.actual_measurement,text=parent.dxf.get('text',''),nearby_annotations=[],inferred_height='标注',direction='未知',comparison_scope='原始尺寸，分解子实体另列',starting_candidates=[],integrity='标注'))
            rendered=[e.plain_text() for e in children if e.dxftype()=='MTEXT']
            points=[Point(tuple(parent.dxf.get(k))[:2]) for k in ('defpoint2','defpoint3')]
            endpoint=[]
            for p in points:
                b=min(neighbors,key=lambda b:p.distance(b['geometry'].boundary))
                other=[]
                for e in doc.modelspace():
                    if e.dxf.layer in REFERENCE_LAYERS.values() or e.dxftype()=='DIMENSION':continue
                    if e.dxftype() not in ('LINE','POLYLINE','LWPOLYLINE'):continue
                    g=geometry(e)
                    if g is not None and p.distance(g)<.05:other.append(dict(handle=e.dxf.handle,layer=e.dxf.layer,distance_m=p.distance(g)))
                endpoint.append(dict(xy=list(p.coords)[0],site_distance_m=p.distance(site.boundary),
                    nearest_neighbor=b['id'],neighbor_wall_distance_m=p.distance(b['geometry'].boundary),
                    road_redline_distance_m=min(p.distance(l) for _,l in roads),other_source_hits=other,
                    reference_hits=[dict(handle=h,distance_m=p.distance(g)) for h,g in geometries.items() if p.distance(g)<.05]))
            dims.append(dict(handle=parent.dxf.handle,display_text=rendered,actual_measurement_m=parent.dxf.actual_measurement,endpoints=endpoint))
    # All reference lines have now been read (dimensions may precede line entities).
    for d in dims:
        for end in d['endpoints']:
            p=Point(end['xy']);end['reference_hits']=[dict(handle=h,distance_m=p.distance(g)) for h,g in geometries.items() if p.distance(g)<.05]
    for row in entities:
        g=geometries.get(row['handle'])
        if g is None:continue
        row['nearby_annotations']=[dict(text=t,handle=h,distance_m=g.distance(p)) for p,t,h in sorted(texts,key=lambda a:g.distance(a[0]))[:5]]
        nearest=min(neighbors,key=lambda b:g.distance(b['geometry'].boundary))
        road_handle,road_line=min(roads,key=lambda item:g.distance(item[1]))
        row['starting_candidates']=[
            dict(kind='用地界',handle=reference_config.get('site_handle'),min_distance_m=g.distance(site.boundary),evidence='几何最短距候选，不据此认定起算'),
            dict(kind='邻楼外墙',handle=nearest['id'],min_distance_m=g.distance(nearest['geometry'].boundary),evidence='几何最短距候选，属性见邻楼表'),
            dict(kind='道路红线',handle=road_handle,min_distance_m=g.distance(road_line),evidence='白名单源道路几何候选')]
        for candidate in reference_config.get('baselines',[]):
            baseline=geometry(doc.entitydb[candidate['handle']])
            row['starting_candidates'].append(dict(kind='其他辅助线',**candidate,min_distance_m=g.distance(baseline)))
        for d in dims:
            if any(any(hit['handle']==row['handle'] for hit in end['reference_hits']) for end in d['endpoints']):
                row['starting_candidates'].append(d)
        row.update(reference_config.get('line_metadata',{}).get(row['handle'],{}))
    groups={}
    for h,layer in REFERENCE_LAYERS.items():
        lines=[geometries[r['handle']] for r in entities if r['layer']==layer and r['handle'] in geometries]
        # Round only floating-point identical endpoints (<0.0000001m), never bridge real gaps.
        clean=[LineString([(round(x,7),round(y,7)) for x,y in g.coords]) for g in lines]
        union=unary_union(clean);polys=list(polygonize(union))
        covered=unary_union([p.boundary for p in polys]) if polys else LineString()
        leftover=union.difference(covered.buffer(1e-6))
        groups[f'H{h}']=dict(geometry=union,polygons=polys,complete=bool(polys) and leftover.length<1e-5,
            leftover_length_m=leftover.length,entity_count=len(lines),integrity='完整闭合面（原始线段端点相接）' if polys and leftover.length<1e-5 else '局部开口线；禁止全局面积/IoU/Hausdorff')
    metadata=dict(xrefs=[dict(name=b.name,path=b.block.dxf.get('xref_path')) for b in doc.blocks if b.block.dxf.get('xref_path')],
        modelspace_counts={str(k):v for k,v in Counter((e.dxf.layer,e.dxftype()) for e in doc.modelspace() if '退距要求$' in e.dxf.layer).items()},
        block_audit=[dict(name=b.name,entity_count=len(b),reference_entities=sum(e.dxf.layer in (*REFERENCE_LAYERS.values(),'退距要求$标注') for e in b)) for b in doc.blocks],
        dimension_measurements=dims,endpoint_rounding_m=1e-7)
    return entities,groups,metadata


def local_deviation(reference,boundary,step=.5):
    """Reference samples matched only to parallel finite boundary segments in projection."""
    def segments(g):
        if g.geom_type in ('LineString','LinearRing'):
            return [LineString([a,b]) for a,b in zip(list(g.coords),list(g.coords)[1:]) if a!=b]
        if g.geom_type=='Polygon':return segments(g.boundary)
        return [s for p in getattr(g,'geoms',[]) for s in segments(p)]
    target=segments(boundary);values=[];total=0;matched_length=0
    for r in segments(reference):
        a,b=r.coords;dx,dy=b[0]-a[0],b[1]-a[1];ln=r.length;n=max(1,math.ceil(ln/step))
        for i in range(n):
            p=r.interpolate((i+.5)*ln/n);total+=1;candidates=[]
            for t in target:
                c,d=t.coords;tx,ty=d[0]-c[0],d[1]-c[1];tl=t.length
                if abs((dx*tx+dy*ty)/(ln*tl))<math.cos(math.radians(5)):continue
                projection=((p.x-c[0])*tx+(p.y-c[1])*ty)/tl
                if 0<=projection<=tl:candidates.append(abs((p.x-c[0])*ty-(p.y-c[1])*tx)/tl)
            if candidates:values.append(min(candidates));matched_length+=ln/n
    values.sort()
    return dict(method='0.5m中点采样；平行≤5°且投影落在有限目标段；最近平行边法向差；非全局Hausdorff',
        sample_count=total,matched_count=len(values),projection_overlap_length_m=matched_length,reference_length_m=reference.length,
        coverage=matched_length/reference.length if reference.length else 0,mean_m=sum(values)/len(values) if values else None,
        p95_m=values[min(len(values)-1,int(.95*len(values)))] if values else None,max_m=max(values) if values else None)


def dimension_baseline_proofs(reference, baselines, dimensions, tolerance_m=.02, step_m=.5):
    """A dimension on a source face plus full-line perpendicular equidistance.

    CAD dimension extension lines may exceed the finite facade at line ends.
    The proof records that supporting-line convention; engine geometry still
    uses finite source walls and their round buffers, never the extended line.
    """
    count=max(1,math.ceil(reference.length/step_m))
    points=[reference.interpolate(i/count,normalized=True) for i in range(count+1)]
    proofs=[]
    for source_id,baseline in baselines.items():
        coords=list(baseline.coords) if baseline.geom_type=='LineString' else list(baseline.exterior.coords)
        for dimension in dimensions:
            ends=[Point(dimension[k][:2]) for k in ('defpoint2','defpoint3')]
            measured=dimension['measurement_m']
            for a,b in zip(coords,coords[1:]):
                face=LineString([a,b]);dx,dy=b[0]-a[0],b[1]-a[1]
                if face.length<1e-8:continue
                if not any(ends[i].distance(face)<=tolerance_m and ends[1-i].distance(reference)<=tolerance_m for i in (0,1)):continue
                distances=[abs((p.x-a[0])*dy-(p.y-a[1])*dx)/face.length for p in points]
                if max(abs(d-measured) for d in distances)>tolerance_m:continue
                proofs.append(dict(baseline_handle=source_id,dimension_handle=dimension['handle'],measurement_m=measured,
                    min_distance_m=min(distances),max_distance_m=max(distances),sample_count=len(points),source_face=[a,b],
                    convention='尺寸端点直接落在有限基线；整线到该外墙支撑线的垂距；端部超出投影不改变引擎有限外墙buffer'))
    return proofs
