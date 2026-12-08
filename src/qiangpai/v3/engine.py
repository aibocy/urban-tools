"""Independent self-boundary, neighbour-pair and road-reference controls."""
import csv
from pathlib import Path
from shapely.geometry import Point, LineString, Polygon
from shapely.ops import nearest_points, unary_union
from shapely.affinity import translate
from .geometry import edges, inset, arc_inset, road_pairs, axis
from .rules import BANDS, b8, d9, spacing, is_highrise
from .io import read_inputs, export, write_json, MissingSiteError


def csvwrite(path,rows):
    with Path(path).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)


def facing_height(building,edge):
    """Nearest height label to the finite facing edge, not a footprint-wide maximum.

    A label is evidence of a local part, not its physical extent. Bounds are retained.
    """
    markers=building.get('height_markers',[])
    if not markers:return None,None,None,'unknown',None
    chosen=min(markers,key=lambda m:Point(m['point']).distance(edge['line']))
    vals=[m['height'] for m in markers]
    status=building.get('height_status','known') if len(set(vals))==1 else 'conditional_nearest_facing_label'
    return chosen['height'],min(vals),max(vals),status,chosen['point']


def self_spacing(edge,band,orientation,cfg):
    # Same-type facing building proxy. The source is always the proposed height.
    ns=abs(edge['n'][1])>=abs(edge['n'][0]); high=band not in ('H10','H24')
    if cfg['district_code']=='old_city':
        high=is_highrise(cfg['use'],cfg['height_references'][band],cfg['project_floors'][band])
    row=(2 if high else 0)+(0 if ns else 1)
    major=orientation=='主要'
    col=(4 if high else 0)+((0 if major else 1) if ns else (3 if major else 2))
    return spacing(cfg['use'],row,col,cfg['height_references'][band],cfg['district_code'],cfg.get('old_city_authorized',False),cfg['parcel_id'])


def pair_spacing(site,edge,building,band,cfg,height):
    if height is None:return None,'第三十五条','邻楼高度unknown'
    n=edge['n'];ns=abs(n[1])>=abs(n[0]);neighbor_blocks=n[1]<0 if ns else n[0]>0
    own_high=band not in ('H10','H24');nhigh=is_highrise(building.get('use','residential'),height,building.get('floors')) if building.get('floors') is not None else height>24
    own_axis=cfg.get('proposed_axis',axis(site)); other_axis=axis(building.get('classification_geometry',building['geometry']))
    blocker_h=height if neighbor_blocks else cfg['height_references'][band]
    blocker_high=nhigh if neighbor_blocks else own_high
    receiver_high=own_high if neighbor_blocks else nhigh
    blocker_axis=other_axis if neighbor_blocks else own_axis
    receiver_axis=own_axis if neighbor_blocks else other_axis
    receiver_form=cfg.get('proposed_form',{}).get(band,'slab') if neighbor_blocks else building.get('form','slab')
    blocker_form=building.get('form','slab') if neighbor_blocks else cfg.get('proposed_form',{}).get(band,'slab')
    row=4 if receiver_high and receiver_form=='tower' else (2 if receiver_high else 0)+(receiver_axis=='EW')
    col=(4 if blocker_high else 0)+(2 if blocker_axis=='EW' else 0)+(0 if ns else 1)
    if blocker_high and blocker_form=='tower':col=8+(0 if ns else 1)
    receiver_use=cfg['use'] if neighbor_blocks else building.get('use',cfg['use'])
    value,cite,formula=spacing(receiver_use,row,col,blocker_h,cfg['district_code'],cfg.get('old_city_authorized',False),cfg['parcel_id'])
    note=f'{"南北向/南侧遮挡" if ns else "东西向/东侧遮挡"}；遮挡方={"邻楼" if neighbor_blocks else "拟建"}；H1={blocker_h}；{formula}；被遮挡用途={receiver_use}，行={row}列={chr(65+col)}；形态/朝向为几何代理'
    return value,cite,note


def opposite(edge,building,all_buildings,blocks,site):
    """Finite projection overlap plus an unobstructed shortest connecting corridor."""
    geom=building['geometry']; coords=list(geom.exterior.coords)
    along=[(x-edge['a'][0])*edge['t'][0]+(y-edge['a'][1])*edge['t'][1] for x,y in coords]
    normal=[(x-edge['a'][0])*edge['n'][0]+(y-edge['a'][1])*edge['n'][1] for x,y in coords]
    if max(along)<=0 or min(along)>=edge['length'] or min(normal)<-.05:
        return False,None,'法向投影不重叠或跨越该边支撑线'
    a,b=nearest_points(edge['line'],geom); connector=LineString([a,b]); gap=connector.length
    for other in all_buildings:
        g=other['geometry']
        # Nested podium/tower footprints are a composite, not intervening parcels.
        if other is building or other.get('source_id',other['id'])==building.get('source_id',building['id']) or g.intersects(geom):continue
        if connector.intersection(g.buffer(-.05)).length>.1:return False,gap,'中间有其他建筑主体'
    for block in blocks:
        if block.intersects(site) or block.intersects(geom):continue
        if connector.intersection(block.buffer(-.05)).length>.1:return False,gap,'中间有其他街坊主体'
    return True,gap,'相对且连接线未穿其他主体'


def pair_exclusion(building,edge,L):
    """Sweep neighbour towards the parcel by L along the shared boundary normal.

    Enforces L-d(s) locally instead of using the minimum gap on the entire edge.
    This is a normal-distance approximation, not a full sunlight simulation.
    """
    if L is None:return Polygon()
    g=building['geometry']; dx=-edge['n'][0]*L;dy=-edge['n'][1]*L
    parts=[g,translate(g,xoff=dx,yoff=dy)]
    cs=list(g.exterior.coords)
    for a,b in zip(cs,cs[1:]):
        quad=Polygon([a,b,(b[0]+dx,b[1]+dy),(a[0]+dx,a[1]+dy)])
        if quad.area>1e-10:parts.append(quad)
    sweep=unary_union(parts)
    reach=max(L,g.length,edge['length'])*3
    a,b=edge['a'],edge['b'];n=edge['n']
    strip=Polygon([(a[0]+n[0]*reach,a[1]+n[1]*reach),(b[0]+n[0]*reach,b[1]+n[1]*reach),(b[0]-n[0]*reach,b[1]-n[1]*reach),(a[0]-n[0]*reach,a[1]-n[1]*reach)])
    return sweep.intersection(strip)


def orientation_for_edge(site, edge, road, use='residential', proposed_axis='NS'):
    """附表八主要/次要朝向。

    - 居住 + 南北向：南/北主要，东/西次要（与是否临路无关）
    - 居住 + 东西向：东/西主要，南/北次要
    - 非居住：有相邻道路的边为主要，无相邻道路（内向）为次要（与拟建轴网无关）
    """
    if use == 'nonresidential':
        if road.get('adjacent'):
            return '主要', '非居住：临路（相邻道路）为主要朝向（附表八）'
        return '次要', '非居住：无相邻道路（内向）为次要朝向（附表八）'
    n = edge['n']
    sector = ('E' if n[0] > 0 else 'W') if abs(n[0]) > abs(n[1]) else ('N' if n[1] > 0 else 'S')
    axis = (proposed_axis or 'NS').upper()
    if axis == 'EW':
        major = sector in ('E', 'W')
        basis = f'居住东西向：东/西主要、南/北次要；本边={sector}'
    else:
        major = sector in ('N', 'S')
        basis = f'居住南北向：南/北主要、东/西次要；本边={sector}'
    return ('主要' if major else '次要'), basis


def construct(site,road_info,buildings,cfg,blocks=()):
    proxy=cfg.get('_edge_proxy',site);es=list(edges(proxy))
    envs={};rows=[];controls=[];previous=site;sensitivity={}
    mode=cfg.get('sunlight_spacing','auto')
    if mode not in ('auto','off'):raise ValueError('sunlight_spacing只能为auto/off；不接受CAD派生固定距离')
    for band in cfg.get('scenario_bands',BANDS):
        distances=[];road_cuts=[];pair_cuts=[];upper_cuts=[];lower_cuts=[];band_rows=[]
        for e,r in zip(es,road_info):
            orientation,basis=orientation_for_edge(proxy,e,r,use=cfg.get('use','residential'),proposed_axis=cfg.get('proposed_axis','NS'))
            highrise=is_highrise(cfg['use'],cfg['height_references'][band],cfg['project_floors'][band]) if cfg['district_code']=='old_city' else None
            B8=b8(band,orientation,cfg['use'],cfg['height_references'][band],highrise=highrise)
            Lself,self_cite,self_formula=self_spacing(e,band,orientation,cfg)
            half=Lself/2; conservative=(cfg.get('conservative_half_L_self',False) and not r['adjacent']) or (r['adjacent'] and cfg.get('road_half_spacing',False))
            D=d9(r['W_m'],band,cfg['district_code'],cfg.get('old_city_authorized',False),cfg['parcel_id']) if r['W_m'] is not None else None
            road_equivalent=(D if r['adjacent'] and cfg.get('road_setback_from_site',False) else max(0,D-r['road_dist_m'])) if D is not None else 0
            B=max(B8,half if conservative else 0)
            candidates=[('B8',B8),('road_D_minus_gap',road_equivalent)]
            if conservative:candidates.append(('0.5L_self',half))
            edge_controls=[]
            def record(kind,value,**kw):
                item=dict(parcel_id=cfg['parcel_id'],height_band=band,edge_id=e['id'],constraint=kind,
                    value_m=value,B8_m=B8,L_self_m=Lself,half_L_self_m=half,L_pair_m=None,
                    neighbor_id='',neighbor_height_source=None,neighbor_H_m=None,neighbor_H_low_m=None,neighbor_H_high_m=None,
                    neighbor_distance_m=None,road_W_m=r['W_m'],road_distance_m=r['road_dist_m'],D_m=D,
                    applicable=True,status='known',source='',selected_marker_xy='',rule_cite='',winner='',max_required_m=None)
                item.update(kw);edge_controls.append(item)
            record('B8',B8,source=f'{orientation}/{band}/{cfg["use"]}',rule_cite='第三十六条/附表八')
            record('0.5L_self',half,source=f'H_self={cfg["height_references"][band]}；{self_formula}',applicable=conservative,status='optional_conservative_only',rule_cite='第三十六条；'+self_cite)
            record('road_D_minus_gap',road_equivalent if D is not None else None,source='实际近侧红线buffer，折算值仅用于法向诊断',applicable=D is not None,status='candidate' if D is not None else 'unknown',rule_cite='第三十七条/附表九'+cfg['district_code']+'民用')
            accepted=[]
            for building in buildings:
                ok,gap,reason=opposite(e,building,buildings,blocks,site)
                h,hlo,hhi,status,marker=facing_height(building,e)
                L,cite,note=pair_spacing(proxy,e,building,band,cfg,h)
                LL=pair_spacing(proxy,e,building,band,cfg,hlo)[0]
                LU=pair_spacing(proxy,e,building,band,cfg,hhi)[0]
                # The table receiver row can change with height: bound by all available labels.
                alternatives=[pair_spacing(proxy,e,building,band,cfg,m['height'])[0] for m in building.get('height_markers',[])]
                valid=[v for v in alternatives if v is not None]
                lowL=min(valid) if valid else LL;highL=max(valid) if valid else LU
                applicable=ok and L is not None and gap<=L and mode=='auto'
                required=max(0,L-gap) if ok and L is not None else None
                if ok and highL is not None:
                    upper_cuts.append(pair_exclusion(building,e,highL));lower_cuts.append(pair_exclusion(building,e,lowL))
                apply_half = (ok and L is not None and mode=='auto') if cfg['district_code']=='old_city' else (applicable and not r['adjacent'])
                if apply_half:
                    B=max(B,L/2)
                    candidates.append(('0.5L_pair_'+building['id'],L/2))
                    record('0.5L_pair_'+building['id'],L/2,neighbor_id=building['id'],neighbor_height_source=building.get('height_source'),neighbor_H_m=h,L_pair_m=L,source=note,rule_cite='第三十六条；'+cite)
                if applicable:
                    pair_cuts.append(pair_exclusion(building,e,L));candidates.append(('neighbor_'+building['id'],required))
                if ok and L is not None and gap>L:reason+='；现状距离已超过L，不参与'
                if mode=='off':reason+='；日照/间距配对开关off（仅保留本建筑退界）'
                record('neighbor_'+building['id'],required,neighbor_id=building['id'],neighbor_height_source=building.get('height_source'),neighbor_H_m=h,
                    neighbor_H_low_m=hlo,neighbor_H_high_m=hhi,neighbor_distance_m=gap,L_pair_m=L,
                    applicable=applicable,status=status,source=reason+'；'+note,selected_marker_xy=str(marker),rule_cite='第三十五条；'+cite)
                if ok:accepted.append((building,h,gap,L,status,note,cite,applicable))
            max_value=max(v for k,v in candidates)
            winner=' + '.join(k for k,v in candidates if abs(v-max_value)<1e-8)
            for item in edge_controls:item.update(winner=winner,max_required_m=max_value)
            controls.extend(edge_controls)
            for b,h,gap,L,status,note,cite,applicable in accepted or [(None,None,None,None,'unknown','无相对已知邻楼','第三十五条',False)]:
                band_rows.append(dict(parcel_id=cfg['parcel_id'],district_code=cfg['district_code'],edge_id=e['id'],edge_type='road' if r['adjacent'] else 'remote_road' if D is not None else 'boundary',orientation=orientation,orientation_basis=basis,height_band=band,W_m=r['W_m'],road_dist_m=r['road_dist_m'],D_m=D,B8_m=B8,neighbor_id=b['id'] if b else '',neighbor_H_m=h,L_m=L,L_status=status,s_control_m=max_value,formula_note=f'B=max(B8,实际相对L_pair/2)；临路半间距按district_code明确分支；conservative={conservative}；L_self={Lself}；{self_formula}；pair适用={applicable}；{note}；道路独立约束；控制={winner}',rule_cite='第三十六条/附表八；'+self_cite+'；'+cite+('；第三十七条/附表九'+cfg['district_code']+'民用' if D is not None else ''),normal_direction=('E' if e['n'][0]>0 else 'W') if abs(e['n'][0])>abs(e['n'][1]) else ('N' if e['n'][1]>0 else 'S'),normal_x=e['n'][0],normal_y=e['n'][1],edge_geometry='原始顶点弦编号；弧段0.01m离散',H_ref_m=cfg['height_references'][band],proposed_form=cfg.get('proposed_form',{}).get(band,'slab'),road_review='原始8边识别与INVENTORY一致；弧段不新增编号',neighbor_gap_m=gap,B_m=B,L_self_m=Lself,half_L_self_m=half,control_rule=winner))
            distances.append(max(B,road_equivalent) if r['adjacent'] and cfg.get('road_setback_from_site',False) else B)
            if D is not None:road_cuts.append(r['near'].buffer(D,cap_style=2,join_style=2))
        def solve(cuts):
            geom=arc_inset(site,distances,proxy,cfg['_source_bulges']) if any(cfg.get('_source_bulges',[])) else inset(site,distances,proxy)
            for cut in road_cuts+cuts:geom=geom.difference(cut)
            geom=geom.intersection(previous).intersection(site).buffer(0)
            # Boolean operations in large source coordinates can leave sub-mm² dust.
            if geom.geom_type=='MultiPolygon':
                geom=unary_union([p for p in geom.geoms if p.area>1e-8])
            return geom
        env=solve(pair_cuts)
        sensitivity[band]=dict(selected_area_m2=env.area,low_height_area_m2=solve(lower_cuts).area,high_height_area_m2=solve(upper_cuts).area,note='局部高度未知范围采用最低/最高标签成对间距敏感性；最大高度仅情景，绝不作为整个轮廓主结果高度；各情景与前档主结果求交')
        envs[band]=env;previous=env;rows.extend(band_rows)
    return envs,rows,sensitivity,controls


def partition_buildings(buildings):
    """Nearest-label Voronoi partition, clipped to the actual footprint.

    Text locations establish conditional local height zones, never a global max.
    Occlusion still uses complete source footprints.
    """
    result=[]
    for b in buildings:
        markers=b.get('height_markers',[])
        unique={tuple(m['point']):m for m in markers}
        if any(len({m['height'] for m in markers if tuple(m['point'])==xy})>1 for xy in unique):
            b=dict(b,height=None,height_markers=[],height_status='unresolved_coincident_conflict',
                   unmatched_reason='同位置不同高度，无法空间分区',match_confidence=0.)
            result.append(b);continue
        if len({m['height'] for m in markers})<2 or len(unique)<2:
            b=dict(b);b['use']='nonresidential' if any('酒店' in t or '商业' in t for t in b.get('texts',[])) else 'residential'
            result.append(b);continue
        for i,(xy,m) in enumerate(unique.items()):
            g=b['geometry']
            for other in unique:
                if other==xy:continue
                dx,dy=other[0]-xy[0],other[1]-xy[1]
                length=(dx*dx+dy*dy)**.5;nx,ny=dx/length,dy/length
                mx,my=(xy[0]+other[0])/2,(xy[1]+other[1])/2
                tx,ty=-ny,nx;reach=max(b['geometry'].length,100)*10
                clip=Polygon([(mx+tx*reach,my+ty*reach),(mx-tx*reach,my-ty*reach),(mx-tx*reach-nx*reach,my-ty*reach-ny*reach),(mx+tx*reach-nx*reach,my+ty*reach-ny*reach)])
                g=g.intersection(clip)
            parts=list(g.geoms) if g.geom_type=='MultiPolygon' else [g]
            for j,part in enumerate(parts):
                if part.is_empty or part.geom_type!='Polygon':continue
                local=dict(b,id=f"{b['id']}:zone{i}.{j}",geometry=part,height=m['height'],height_markers=[m],height_status='conditional_text_voronoi',source_id=b['id'])
                local['use']='nonresidential' if any('酒店' in t or '商业' in t for t in b.get('texts',[])) else 'residential'
                dims=[LineString([a,c]).length for a,c in zip(list(part.minimum_rotated_rectangle.exterior.coords),list(part.minimum_rotated_rectangle.exterior.coords)[1:])]
                local['form']='tower' if m['height']>24 and max(dims)<=40 and m['height']/max(dims)>1.5 else 'slab'
                result.append(local)
    return result


def run(cfg,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    try:
        site,segments,blocks,buildings,notes=read_inputs(cfg)
    except MissingSiteError as exc:
        diag=dict(status='insufficient_data',reason=str(exc),district_code=cfg['district_code'],
                  missing=['已确认用地红线','已确认邻楼房屋线及数值高度','道路红线对'],
                  checks=dict(site_area=None,nested=None,nonempty=None,setback_range=None),comparison='无对照')
        write_json(out/'diagnostics.json',diag)
        return diag
    roads=road_pairs(cfg.get('_edge_proxy',site),segments,blocks)
    height_table=[{k:v for k,v in b.items() if k!='geometry'} for b in buildings]
    write_json(out/'neighbor_heights.json',height_table)
    csvwrite(out/'neighbor_heights.csv',[dict(id=b['id'],raw_annotations=' / '.join(b['texts']),
        quality=' / '.join(str(m['quality'] or '') for m in b['height_evidence']),
        floors=' / '.join(str(m['floors'] or '') for m in b['height_evidence']),height_m=b['height'],
        source=' / '.join(sorted({m['source'] for m in b['height_markers']})),
        confidence=b['match_confidence'],unmatched_reason=b['unmatched_reason'],
        evidence_json=__import__('json').dumps(b['height_evidence'],ensure_ascii=False)) for b in buildings])
    buildings=partition_buildings(buildings)
    envs,rows,sensitivity,controls=construct(site,roads,buildings,cfg,blocks)
    csvwrite(out/'edge_controls.csv',controls)
    export(site,envs,roads,buildings,cfg,out);csvwrite(out/'params_table.csv',rows)
    diagnostics=dict(source_neighbors=height_table,text_diagnostics=cfg.get('_text_diagnostics',[]),notes=notes,site_area_m2=site.area,source_edge_count=len(roads),sunlight_spacing=cfg.get('sunlight_spacing','auto'),road_review=[{k:v for k,v in r.items() if k not in ('near','far')} for r in roads],neighbors=[{k:v for k,v in b.items() if k!='geometry'} for b in buildings],sensitivity=sensitivity,nested={b:envs[b].difference(site if i==0 else envs[BANDS[i-1]]).area<1e-7 for i,b in enumerate(BANDS)},height_references=cfg['height_references'],source_bulges=cfg.get('_source_bulges',[]),conservative_half_L_self=cfg.get('conservative_half_L_self',False))
    diagnostics['checks'] = dict(nonempty={b:not g.is_empty for b,g in envs.items()},
        valid={b:g.is_valid for b,g in envs.items()},
        b8_table_values=all(abs(r['B8_m']-b8(r['height_band'],r['orientation'],cfg['use'],r['H_ref_m']))<1e-8 for r in rows),
        d9_table_values=all(r['D_m'] is None or r['D_m']==d9(r['W_m'],r['height_band']) for r in rows),
        boundary_min_distance_m={b:g.distance(site.boundary) for b,g in envs.items()},
        b8_geometry_minimum=all(g.distance(site.boundary)>=min(r['B8_m'] for r in rows if r['height_band']==b)-.02 for b,g in envs.items()))
    write_json(out/'diagnostics.json',diagnostics)
    return diagnostics
