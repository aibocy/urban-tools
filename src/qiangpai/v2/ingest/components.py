"""Separate a lower enclosing footprint from independently annotated towers."""
import re
from shapely.geometry import Point
from shapely.ops import unary_union
from .heights import resolve
from qiangpai.v2.health.overlay import covers_tol


def separate_nested(records, settings):
    buildings=[r for r in records if r['role']=='neighbor_bldg' and not r.get('group') and not r.get('duplicate_of')]
    for parent in buildings:
        if not parent.get('height_conflict'):continue
        children=[r for r in buildings if r is not parent and not r.get('height_conflict') and r['geom'].area<parent['geom'].area and r['geom'].intersection(parent['geom']).area/r['geom'].area >= settings.get('nested_component_overlap_ratio',.9999)]
        if not children:continue
        remainder=parent['geom'].difference(unary_union([r['geom'] for r in children]))
        labels=[e for e in parent['height_source_fields'] if covers_tol(remainder,Point(e['position']))]
        if not labels or max(e['height'] for e in labels)>=min(r['height_for_spacing_m'] for r in children):continue
        evidence=[dict(text=e['raw_text'],position=e['position'],handle=e['src_handle']) for e in labels]
        evidence += [t for t in parent['raw_annotations'] if covers_tol(remainder,Point(t['position'])) and re.search(r'\d+\s*F\b',t['text'],re.I)]
        local=dict(parent,geom=remainder,src_handle=parent['src_handle']+'/lower',parent_handle=parent['src_handle'],group=False,
                   component_basis='母轮廓扣独立标高塔楼；余部内部自身高度标注')
        local.update(resolve(evidence,settings['conservative_height_by_band'][settings['unknown_height_band']],settings.get('floor_height_m',3.),settings.get('parapet_m',1.5)))
        parent.update(group=True,subdivision_source='嵌套塔楼与低层余部分体；母轮廓仅追溯')
        local.update(area_m2=remainder.area,vertices_m=list(remainder.exterior.coords)[:-1] if remainder.geom_type=='Polygon' else [],bulges=[])
        records.append(local)
    return records
