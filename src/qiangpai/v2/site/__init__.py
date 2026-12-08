"""M1: v3 boundary controls plus explicit all-direction neighbour exclusions."""
import csv
import json
import math
from pathlib import Path
from shapely.geometry import Polygon, LineString, Point, mapping, shape
from shapely.ops import unary_union
from qiangpai.v3.engine import partition_buildings
from .envelope import construct, construct_spacing_range
from qiangpai.v3.geometry import road_pairs, is_road_centerline
from qiangpai.v3.rules import spacing, ROW_NAMES
from qiangpai.v2.io import feature, collection, dump
from qiangpai.v2.ingest.reader import inventory_module


def exclusion_buffer(geometry,distance,quad_segs=64):
    """Circumscribed chord approximation: no arc chord falls inside required L."""
    radius=distance/math.cos(math.pi/(4*quad_segs))
    return geometry.buffer(radius,quad_segs=quad_segs)


from .spacing import spacing_cell, directional_exclusions, check_columns, classification, merged_facing_strips


def buildable_union(envelope, exclusions_by_form, special_exclusions=()):
    """Union of permitted-form feasible sets for an optimistic M2 area bound.

    P3 must still enforce the candidate's own form-specific exclusions.
    """
    common=list(special_exclusions)
    by_form={form:envelope.difference(unary_union([*common,*cuts])) for form,cuts in exclusions_by_form.items()}
    return unary_union(list(by_form.values())),by_form


def assemble(records, reports, cfg, request):
    primary=records[cfg['primary_file']]
    red=next(r for r in primary if r['role']=='redline' and r['src_handle']==cfg['primary_handle'])
    neighbors=[r for rs in records.values() for r in rs if r['role']=='neighbor_bldg' and not r.get('duplicate_of') and not r.get('group')]
    roads=[r for rs in records.values() for r in rs if r['role']=='road_redline']
    special=[r for values in records.values() for r in values if r['role']=='special_obstacle' and r['geom'].geom_type in ('Polygon','MultiPolygon') and r.get('outline_kind','exact')=='exact']
    def serial(r):return dict(geom=mapping(r['geom']),**{k:v for k,v in r.items() if k!='geom'})
    return dict(project_id=cfg['project_id'],project_name=cfg['project_name'],unit='m',crs=request['crs']['target'],
                north_angle_deg=reports[cfg['primary_file']]['north']['north_angle_deg'],north_status=reports[cfg['primary_file']]['north']['status'],
                region_pack=cfg['region_pack'],district_code=cfg['district_code'],ground_elev=cfg.get('ground_elev'),
                aviation_limit_elev=cfg.get('aviation_limit_elev'),site_redline=serial(red),road_redlines=[serial(r) for r in roads],
                neighbors=[serial(r) for r in neighbors],
                **(dict(compatibility_neighbors=[serial(r) for r in primary if r['role']=='neighbor_bldg' and not r.get('duplicate_of') and not r.get('parent_handle') and (not r.get('group') or r.get('subdivision_source'))]) if request.get('neighbor_subdivisions') else {}),special_setbacks=[serial(r) for r in special],
                disclaimer='方案示意，非报批',assumptions=cfg['assumptions'])


def run(data,cfg,special_rules,out):
    out=Path(out);site=shape(data['site_redline']['geom']);proxy=Polygon(data['site_redline']['vertices_m'])
    edge_segments=[];centerline_segments=[];blocks=[]
    for r in data['road_redlines']:
        g=shape(r['geom']);pts=list(g.exterior.coords) if g.geom_type=='Polygon' else list(g.coords)
        if cfg['road_semantics']=='blocks' and g.geom_type=='Polygon':blocks.append(g)
        target=centerline_segments if is_road_centerline(r.get('src_layer'),r.get('role')) else edge_segments
        target.extend((r['src_handle'],LineString([a,b])) for a,b in zip(pts,pts[1:]) if a!=b)
    roads=road_pairs(proxy,edge_segments,blocks,centerlines=centerline_segments)
    from .roads import classify_adjacent
    roads=classify_adjacent(proxy,edge_segments,roads,cfg.get('road_adjacency',{}))
    from .road_corridors import find_road_corridors, attach_corridor_widths
    road_corridors=find_road_corridors(site,edge_segments)
    roads=attach_corridor_widths(proxy,roads,road_corridors)
    cfg=dict(cfg,_road_corridors=road_corridors)
    if cfg.get('inventory_script'):
        inv=inventory_module(cfg['inventory_script'])
        source_site=dict(vertices=data['site_redline']['vertices_m'],geometry_vertices=list(site.exterior.coords))
        source_roads=[]
        for r in data['road_redlines']:
            g=shape(r['geom']);closed=g.geom_type=='Polygon'
            source_roads.append(dict(handle=r['src_handle'],closed=closed,polygon_valid=g.is_valid,
                                     geometry_vertices=list(g.exterior.coords) if closed else list(g.coords)))
        inventory_roads=inv.road_edges(source_site,source_roads,1.,cfg['road_semantics']=='blocks')
        dump(out/'inventory_road_edges.json',inventory_roads)

    def building_records(neighbors):
        buildings=[]
        for b in neighbors:
            h=b['height_for_spacing_m']
            markers=[dict(point=shape(b['geom']).representative_point().coords[0],height=h,source=b['height_source'])]
            buildings.append(dict(id=b['src_handle'],geometry=shape(b.get('spacing_measurement_geom',b['geom'])),height=h,floors=b.get('height_floors'),height_status=b['height_status'],height_source=b['height_source'],height_markers=markers,classification_geometry=shape(b['geom']),
                                  form=classification(b)['spacing_form'],use=b['use'],texts=[t['text'] for t in b['raw_annotations']]))
        expanded=[]
        for b in buildings:
            parts=list(b['geometry'].geoms) if b['geometry'].geom_type=='MultiPolygon' else [b['geometry']]
            for i,g in enumerate(parts):
                if not g.is_empty and g.geom_type=='Polygon':expanded.append(dict(b,geometry=g,id=b['id'] if len(parts)==1 else b['id']+'/component/'+str(i)))
        return expanded
    # Compatibility envelope preserves existing v3 controls, while mandatory new
    # height-priority and unknown-height rules are enforced by exclusion faces.
    # This does not authorize any relaxation of final buildable geometry.
    current_buildings=building_records(data['neighbors'])
    if cfg.get('boundary_compatibility') and not cfg.get('unified_spacing_height',True):
        buildings=partition_buildings(building_records(data.get('compatibility_neighbors',data['neighbors'])))
    else:buildings=current_buildings
    engine_cfg=dict(cfg,north_angle_deg=data['north_angle_deg'],scenario_bands=list(cfg['height_tiers']),parcel_id=cfg['project_id'],_edge_proxy=proxy,_source_bulges=data['site_redline']['bulges'])
    overrides=cfg.get('spacing_measurement_overrides',[])
    def measured_geometry(source,band,original):
        for override in overrides:
            if source==override['source_id'] and band in override['bands']:
                return shape(json.loads(Path(override['geometry_file']).read_text()))
        return original
    def configured_construct(source_buildings,settings):
        if not overrides and not any(b['height_status']=='unknown' for b in source_buildings):return construct(site,roads,source_buildings,settings,blocks)
        envelopes={};all_rows=[];all_controls=[];all_sensitivity={};previous=site
        for band in settings['scenario_bands']:
            local=[dict(b,geometry=measured_geometry(b['id'],band,b['geometry'])) for b in source_buildings]
            for b in local:
                if b['height_status']=='unknown':
                    b['height']=cfg['conservative_height_by_band'][band]
                    b['height_markers']=[dict(point=b['geometry'].representative_point().coords[0],height=b['height'],source='band_upper_bound')]
            result=construct(site,roads,local,dict(settings,scenario_bands=[band]),blocks)
            result[0][band]=result[0][band].intersection(previous)
            previous=result[0][band]
            envelopes.update(result[0]);all_rows.extend(result[1]);all_sensitivity.update(result[2]);all_controls.extend(result[3])
        return envelopes,all_rows,all_sensitivity,all_controls
    envs,rows,sensitivity,controls=configured_construct(buildings,engine_cfg)
    features=[feature(site,kind='site_redline',rule_ref='用户指认规划用地界线',measured_from='红线')]
    for band,g in envs.items():
        features.append(feature(g,kind='envelope_by_height',h_band=band,rule_ref='第三十六条；退界包络（仅退用地红线）',measured_from='用地红线',area_m2=g.area))
    form_envs={};form_controls=[]
    for form in cfg['proposed_forms']:
        local_cfg=dict(engine_cfg,proposed_form={band:form for band in envs})
        form_buildings=current_buildings if any(b.get('parent_handle') for b in data['neighbors']) else buildings
        result=configured_construct(form_buildings,local_cfg)
        form_envs[form]=result[0]
        form_controls.extend(dict(c,form=form,orientation=cfg.get('proposed_axis','NS'),tier=c['height_band']) for c in result[3])
        for band,g in form_envs[form].items():
            features.append(feature(g,kind='envelope_by_form',h_band=band,form=form,rule_ref='第三十六条；退界包络（仅退用地红线 max(B8,0.5L)，不含道路）',measured_from='用地红线',area_m2=g.area))
    # 退距范围：临路 D 与邻栋 L 折算到用地红线后取严，尖角包络（与退界分层）。
    spacing_ranges={};spacing_controls=[]
    for form in cfg['proposed_forms']:
        local_cfg=dict(engine_cfg,proposed_form={band:form for band in envs})
        form_buildings=current_buildings if any(b.get('parent_handle') for b in data['neighbors']) else buildings
        sr, sc = construct_spacing_range(site, roads, form_buildings, local_cfg, blocks)
        spacing_ranges[form]=sr
        spacing_controls.extend(dict(c, form=form, orientation=cfg.get('proposed_axis','NS'), tier=c['height_band']) for c in sc)
        for band,g in sr.items():
            features.append(feature(g,kind='spacing_range_by_form',h_band=band,form=form,rule_ref='退距范围：临路D折算红线、邻栋沿对向墙平行外推L取严',measured_from='用地红线/道路近边/邻栋外墙',area_m2=g.area))
    for band in envs:
        g=unary_union([spacing_ranges[form][band] for form in cfg['proposed_forms']])
        features.append(feature(g,kind='spacing_range_by_height',h_band=band,rule_ref='各楼型退距范围并集',measured_from='用地红线',area_m2=g.area))
    # Merge spacing governing rows into form_controls so UI can label 退距 winners.
    form_controls.extend(spacing_controls)
    exclusions={band:{form:[] for form in cfg['proposed_forms']} for band in envs};special_cuts={band:[] for band in envs};checks=[]
    for b in data['neighbors']:
        for band in envs:
            for form in cfg['proposed_forms']:
                from qiangpai.layout.north import to_north
                local=dict(b,geom=mapping(to_north(shape(b['geom']),data['north_angle_deg'])))
                if b['height_status']=='unknown':local['height_for_spacing_m']=cfg['conservative_height_by_band'][band]
                high=cfg.get('project_floors',{}).get(band,cfg['height_references'][band]/3)>=10
                if cfg.get('use')=='nonresidential':
                    high=cfg['height_references'][band]>24  # 第五十五条（七）高层民用非居住：高度大于24m
                ew=cfg.get('proposed_axis','NS')=='EW'
                pc=dict(row=4 if high and form=='tower' else (2 if high else 0)+ew,
                        col=8 if high and form=='tower' else (4 if high else 0)+2*ew,
                        orientation='东西向' if ew else '南北向',azimuth_deg=0. if ew else 90.)
                cells={direction:spacing_cell(local,cfg['height_references'][band],form,cfg['district_code'],direction,proposed_classification=pc,authorized=cfg.get('old_city_authorized',False),parcel_id=cfg['project_id'],proposed_use=cfg.get('use','residential')) for direction in ('S','N','E','W')}
                for g,cell in directional_exclusions(measured_geometry(b['src_handle'],band,shape(b.get('spacing_measurement_geom',b['geom']))),cells,site,exclusion_buffer,data['north_angle_deg']):
                    exclusions[band][form].append(g)
                    props=dict(kind='neighbor_exclusion',source_id=b['src_handle'],h_band=band,form=form,measured_from='邻栋外轮廓→拟建外轮廓',height_basis=local['height_for_spacing_m'],height_status=b['height_status'],height_source=b['height_source'],**cell)
                    features.append(feature(g,**props))
                    checks.append(dict(**check_columns(cell),check_id=f"{b['src_handle']}/{band}/{form}/{cell['sector']}",对象A=b['src_handle'],对象B=band+'/'+form,关系类型='周边间距禁建区',规范条文_单格=cell['rule_ref'],要求值=cell['L_m'],实测值='',结论='缺依据，禁止该扇区落楼' if cell['blocked'] else '生成约束，待方案校核',备注=cell['sector']+'；'+cell['formula']+'；用途来源='+b['use_evidence']+'；'+b['height_note']+'；方案示意，非报批'))
        if b['sunlight_protected']:
            features.append(feature(shape(b['geom']),kind='sunlight_protection',source_id=b['src_handle'],height_basis=b['height_for_spacing_m'],rule_ref='第三十五条；大寒日3h，P3调用sunlight.offsite',measured_from='住宅外轮廓；窗位待补',status='待拟建方案/逐户窗位，不代表日照通过'))
    # Cross-building merge: similar-orientation site-facing occluding edges of different
    # neighbours share one axis (the edge nearest the site) and one straight parallel
    # offset line, bridging gaps between buildings in a row instead of scalloping.
    for band in envs:
        for form in cfg['proposed_forms']:
            records=[]
            for f in features:
                pr=f['properties']
                if pr.get('kind')=='neighbor_exclusion' and pr.get('h_band')==band and pr.get('form')==form:
                    for r in pr.get('facing_edge_records') or []:
                        records.append(dict(r,source_id=pr.get('source_id')))
            for g,cl in merged_facing_strips(records,site):
                gov=cl['gov'];gov_cell=gov.get('cell') or {}
                if not gov_cell:
                    gov_cell=dict(L_m=gov.get('L'),blocked=gov.get('blocked'))
                ids=sorted({r.get('source_id') for r in cl['items'] if r.get('source_id')})
                exclusions[band][form].append(g)
                props=dict(kind='neighbor_exclusion',source_id=gov.get('source_id'),h_band=band,form=form,measured_from='邻栋外轮廓→拟建外轮廓',
                           **dict(gov_cell,sector='facade',adjacent_directions=list(gov['directions']),
                                  facade_segments=[r['pts'] for r in cl['items']],merged_source_ids=ids,
                                  position_basis='相近朝向的成排遮挡面合并：以最靠近用地的遮挡边为共同轴，一条平行偏移 L 的直线（跨栋连成一条，不逐栋扇贝）'))
                features.append(feature(g,**props))
    for rule in special_rules or []:
        selected=[shape(r['geom']) for r in data['special_setbacks'] if r['parent_insert']==rule['source']['handle'] or r['src_handle'] in [rule['source']['handle'],*rule['source'].get('extra_handles',[])] or r['src_layer']==rule['source'].get('layer')]
        if not selected:raise ValueError('特殊设施指认未读出 '+str(rule['source']))
        union=unary_union(selected)
        for band in envs:
            distance=rule['distance_by_height_class'][band];g=exclusion_buffer(union,distance)
            special_cuts[band].append(g)
            features.append(feature(g,kind='special_exclusion',h_band=band,type=rule['type'],source=rule['source'],L_m=distance,rule_ref=rule['rule_ref'],measured_from='特殊设施并集外轮廓→拟建外轮廓'))
    buildables={};deductions=[]
    for band,g in envs.items():
        optimistic=unary_union([form_envs[form][band] for form in cfg['proposed_forms']]).difference(unary_union(special_cuts[band]) if special_cuts[band] else Polygon())
        features.append(feature(optimistic,kind='optimistic_by_height',h_band=band,rule_ref='退界包络−特殊退让；不扣退距，M2乐观上界',measured_from='用地红线/特殊设施外轮廓'))
        by_form={}
        for form in cfg['proposed_forms']:
            sr=spacing_ranges[form][band]
            env=form_envs[form][band]
            special=unary_union(special_cuts[band]) if special_cuts[band] else Polygon()
            available=env.intersection(sr)
            if not special.is_empty:
                available=available.difference(special)
            available=available.buffer(0)
            if available.geom_type=='MultiPolygon':
                available=unary_union([p for p in available.geoms if p.area>1.0])
            by_form[form]=available
        combined=unary_union(list(by_form.values()))
        buildables[band]=combined
        for form,available in by_form.items():
            env=form_envs[form][band]
            sr=spacing_ranges[form][band]
            steps=[
                dict(source='退界包络',rule_ref='第三十六条；仅退用地红线 max(B8,0.5L)',deducted_m2=site.area-env.area,remaining_m2=env.area),
                dict(source='退距范围',rule_ref='临路D折算红线、邻栋沿对向墙平行外推L取严',deducted_m2=env.area-env.intersection(sr).area,remaining_m2=env.intersection(sr).area),
            ]
            remaining=env.intersection(sr)
            for cut in [f for f in features if f['properties']['kind']=='special_exclusion' and f['properties']['h_band']==band]:
                after=remaining.difference(shape(cut['geometry']))
                steps.append(dict(source=cut['properties']['type'],rule_ref=cut['properties']['rule_ref'],deducted_m2=remaining.area-after.area,remaining_m2=after.area))
                remaining=after
            deductions.append(dict(h_band=band,form=form,site_area_m2=site.area,steps=steps,final_m2=available.area,order_note='可建=退距范围∩退界范围（−特殊退让）'))
            features.append(feature(available,kind='buildable_by_form',h_band=band,form=form,area_m2=available.area,rule_ref='可建范围=退距范围∩退界范围',measured_from='用地红线'))
    for band,g in buildables.items():features.append(feature(g,kind='buildable_by_height',h_band=band,area_m2=g.area,rule_ref='各楼型可建区并集；可建=退距∩退界',measured_from='用地红线'))
    for item in features:
        props=item['properties']
        if 'h_band' in props:
            props.update(tier=props['h_band'],orientation=cfg.get('proposed_axis','NS'))
            if props['kind']=='envelope_by_form':props['layer']='ENV_'+props['tier']+'_'+props['orientation']+'_'+props['form']
    dump(out/'site_conditions.geojson',collection(features))
    dump(out/'edge_controls_by_form.json',form_controls)
    dump(out/'edge_controls.json',controls)
    dump(out/'deduction_audit.json',deductions)
    dump(out/'road_review.json',[{k:(mapping(v) if k in ('near','far') and v is not None else v) for k,v in r.items()} for r in roads])
    columns=['check_id','对象A','对象B','关系类型','规范条文/单格','要求值','实测值','结论','备注','被遮挡楼朝向+方位角','遮挡楼朝向+方位角','相对方位（角度+南/东）','推出列码','x向投影重叠长度','y向投影重叠长度','方位判据','boundary_case']
    with (out/'checks_neighbors.csv').open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=columns);w.writeheader()
        for r in checks:r['规范条文/单格']=r.pop('规范条文_单格');w.writerow(r)
    return envs,buildables,roads
