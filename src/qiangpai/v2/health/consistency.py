"""Read-only baseline footprint containment; never feeds constraint generation."""
from pathlib import Path
import json
from shapely.geometry import shape, mapping
from shapely.ops import unary_union
from .overlay import covers_tol


def scheme_checks(conditions,schemes,neighbors=(),district="other",authorized=False,parcel_id=None,north_angle_deg=0,projection_overlap_threshold_m=.05):
    features=conditions['features'];rows=[]
    for scheme in schemes:
        for f in json.loads(Path(scheme['path']).read_text())['features']:
            p=f['properties']
            if p.get('layer')!=scheme.get('layer','QP_BLDG'):continue
            g=shape(f['geometry']);band=p['band'];form=p['spacing_form']
            available=unary_union([shape(v['geometry']) for v in features if v['properties']['kind']=='buildable_by_form' and v['properties']['h_band']==band and v['properties']['form']==form])
            conflicts=[]
            for v in features:
                q=v['properties']
                if q['kind'] not in ('neighbor_exclusion','special_exclusion') or q['h_band']!=band or (q['kind']=='neighbor_exclusion' and q['form']!=form):continue
                area=g.intersection(shape(v['geometry'])).area
                if area>.001:conflicts.append(dict(source_id=q.get('source_id',q.get('type')),sector=q.get('sector'),overlap_m2=area,rule_ref=q['rule_ref'],L_m=q['L_m'],formula=q.get('formula'),H1_m=q.get('H1_m')))
            pairs=[actual_pair_checks(dict(p,geom=f['geometry'],north_angle_deg=north_angle_deg,projection_overlap_threshold_m=projection_overlap_threshold_m),n,district,authorized,parcel_id) for n in neighbors]
            failed=[v for v in pairs if not v['passes_assumed_inputs']]
            rows.append(dict(actual_pair_checks=pairs,actual_pair_status=('CONDITIONAL' if any(v.get('distance_disagreement') for v in pairs) else 'FAIL' if failed else 'PASS') if pairs else 'NOT_RUN',actual_pair_failures=failed,scheme=scheme['name'],bldg_id=p['bldg_id'],band=band,form=form,height_m=p['height_m'],envelope_version='v2 P1：扣邻栋间距后的可建包络（区别于v3未扣邻栋间距）',covered=covers_tol(available,g),outside_area_m2=g.difference(available).area,conflicts=conflicts,
                             diagnosis=('实高逐对存在不满足项；若用途或高度有假设，属于条件性不满足，不能据此认定实测违规' if failed else '实高逐对通过；档级未覆盖属于档高/楼型代理差异，不能直接认定实际违规') if pairs else '未执行实高逐对诊断',
                             disclaimer='方案示意，非报批'))
    return rows


def actual_pair_checks(proposed, neighbor, district='other', authorized=False, parcel_id=None):
    """Actual floors/roof height and pair geometry, independently of band zones.

    Facing exterior projection selects the blocking relation; centroid bearing
    is reference only. Both/neither projection overlap evaluates both cells. No fallback for
    ambiguous cells. Conflicted/unknown neighbour heights retain conditionality.
    """
    from qiangpai.layout.geometry import classify
    from qiangpai.layout.north import to_north
    from qiangpai.v2.site.spacing import spacing_cell,rectangle_sides,rectangle_angle,orientation,relative_directions,projection_directions
    g=to_north(shape(proposed['geom']),proposed.get('north_angle_deg',0))
    n=to_north(shape(neighbor['geom']),proposed.get('north_angle_deg',0))
    x,y,xx,yy=g.bounds;a,b,c,d=n.bounds
    ox=min(xx,c)-max(x,a)>1e-8;oy=min(yy,d)-max(y,b)>1e-8
    dirs=[0] if ox and not oy else [1] if oy and not ox else [0,1]
    width,depth=rectangle_sides(g)
    pc=classify(dict(width=width,depth=depth),proposed['height_m'],proposed['floors'],rectangle_angle(g))
    pc.update(orientation(g),rectangle_long_m=width,rectangle_short_m=depth)
    local=dict(neighbor,geom=mapping(n))
    angle,_=relative_directions(g,n)
    sectors,projection=projection_directions(g,n,proposed.get('projection_overlap_threshold_m',.05))
    cells=[]
    for sector in sectors:
        cell=spacing_cell(local,proposed['height_m'],pc['spacing_form'],district,sector,pc,authorized,parcel_id)
        reverse=sector in ('N','W')
        receiver,blocker=(n,g) if reverse else (g,n)
        relative_angle=(angle+180)%360 if reverse else angle
        cell.update(**projection,relative_azimuth_deg=relative_angle,
                    relative_position=('北侧','东侧','南侧','西侧')[int((relative_angle+45)%360//90)],
                    candidate_sector=sector,
                    relative_dx_m=blocker.centroid.x-receiver.centroid.x,
                    relative_dy_m=blocker.centroid.y-receiver.centroid.y,
                    neighbor_from_proposed_azimuth_deg=angle,
                    receiver_id=neighbor['src_handle'] if reverse else '拟建楼',
                    blocker_id='拟建楼' if reverse else neighbor['src_handle'],
                    angle_basis='正北0°顺时针0–360°；已按north_angle_deg校正',
                    north_angle_deg=proposed.get('north_angle_deg',0))
        cells.append(cell)
    chosen=max(cells,key=lambda q:float('inf') if q['blocked'] else q['L_m'])
    overlap=g.intersection(n).area>1e-9
    quick_distance=max(0,b-yy,y-d) if dirs==[0] else max(0,a-xx,x-c) if dirs==[1] else g.distance(n)
    distance=g.distance(n)
    quick_ok=not overlap and not chosen['blocked'] and quick_distance+.001>=chosen['L_m']
    ok=not overlap and not chosen['blocked'] and distance+.001>=chosen['L_m']
    uncertain=neighbor.get('height_conflict',False) or neighbor.get('height_status')=='unknown' or (chosen['order']=='拟建遮挡邻栋' and neighbor.get('use_evidence','').startswith('假设'))
    disagreement=ok!=quick_ok
    status='CONDITIONAL' if disagreement else 'PASS' if ok else 'UNRESOLVED' if chosen['blocked'] else 'CONDITIONAL_FAIL' if uncertain else 'FAIL'
    return dict(source_id=neighbor['src_handle'],status=status,passes_assumed_inputs=ok,conditional_inputs=uncertain,
                distance_m=distance,quick_screen_distance_m=quick_distance,quick_screen_passes=quick_ok,distance_disagreement=disagreement,
                distance_note='斜向布置量法摘录未明' if disagreement else '',required_m=chosen['L_m'],margin_m=None if chosen['blocked'] else distance-chosen['L_m'],
                cells=cells,governing_cell=chosen,proposed_classification=pc,
                boundary_case=projection['boundary_case'],neighbor_height_source=neighbor.get('height_source'),neighbor_height_m=neighbor['height_for_spacing_m'],neighbor_height_status=neighbor.get('height_status'),neighbor_height_conflict=neighbor.get('height_conflict',False),
                measured_from='技规附录（六）：两外墙多边形真实最短水平距离（shapely distance）；正交垂距仅快筛；容差1mm')
