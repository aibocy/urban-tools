"""Closed-region union and configured morphological removal of protrusions."""
from shapely.geometry import Polygon
from shapely.ops import unary_union


def outlines(regions,protrusion_max_m=2.):
    union=unary_union(regions)
    parts=list(union.geoms) if union.geom_type=='MultiPolygon' else [union]
    exact=unary_union([Polygon(p.exterior) for p in parts if not p.is_empty])
    # Opening cannot invent a new exterior outside the measured closed regions.
    core=exact.buffer(-protrusion_max_m,join_style='mitre').buffer(protrusion_max_m,join_style='mitre').intersection(exact)
    return exact,core


def attach_protrusions(records, settings):
    """Union explicitly selected accessory layers, uniquely overlapping a wall.

    Geometry alone cannot prove a balcony: ambiguous/unmatched candidates remain
    review items. Classification always uses the original wall, not this union.
    """
    from shapely.geometry import mapping
    buildings=[r for r in records if r['role']=='neighbor_bldg' and not r.get('group') and not r.get('duplicate_of')]
    reviews=[]
    for candidate in records:
        if candidate['role']!='partition_candidate' or candidate['src_layer'] not in settings.get('layers',[]):continue
        g=candidate['geom']
        if g.geom_type!='Polygon' or g.area==0:continue
        matches=[b for b in buildings if (g.intersection(b['geom']).area/g.area>=settings['minimum_overlap_ratio'] or g.boundary.intersection(b['geom'].boundary.buffer(.001)).length>=settings.get('minimum_shared_edge_m',2.)) and g.difference(b['geom']).area>0.001 and g.difference(b['geom'].buffer(settings['maximum_projection_m'])).area<0.001]
        status='未识别/归属不唯一'
        if len(matches)==1:
            b=matches[0]
            old=__import__('shapely').geometry.shape(b.get('spacing_measurement_geom',mapping(b['geom'])))
            b['spacing_measurement_geom']=mapping(old.union(g))
            b.setdefault('spacing_protrusion_sources',[]).append(candidate['src_handle'])
            status='唯一重叠归属；外轮廓并集，所有档所有边生效'
        reviews.append(dict(handle=candidate['src_handle'],matches=[b['src_handle'] for b in matches],status=status))
    return reviews
