"""图集三类线拼装；不推算库中缺失的精确建筑面积。"""
from shapely import affinity
from shapely.geometry import Polygon, box, Point
from shapely.ops import unary_union
from .common import read_json, feature

AREA_NOTE = '按图集面积档中值，精确建筑面积待复核；已含公摊，不另加核心筒'


def load_library(path, codes=None, allow_partial=False):
    catalog = read_json(path)
    selected = codes if codes is not None else ['E1', 'D1', 'C1', 'B1']
    if not isinstance(selected, list) or not selected or any(not isinstance(c,str) for c in selected) or len(set(selected)) != len(selected):
        raise ValueError('户型编号须为非空、不重复的文字列表')
    lookup = {u['code']: u for u in catalog['units']}
    result = []
    for code in selected:
        if code not in lookup: raise ValueError('未知户型编号：'+code)
        u = lookup[code]
        if u['geometry_status'] != 'ok' and not allow_partial:
            raise ValueError('未核实套型 '+code+' 需开启允许未核实套型')
        g = u['geometry']
        if g['unit'] != 'mm': raise ValueError('户型几何单位必须为毫米')
        lo, hi = map(float, u['area_band'].split('-'))
        lines = {k: Polygon([(x*.001,y*.001) for x,y in g[k]]) for k in ('floor_outline','unit_outline')}
        lines['balcony_outline'] = unary_union([Polygon([(x*.001,y*.001) for x,y in ring]) for ring in g['balcony_outline']])
        # 图集A系列的主阳台位于图面上方；整体旋转180度后保持主阳台向南。
        original_rotation=0
        if lines['balcony_outline'].centroid.y > lines['floor_outline'].centroid.y:
            origin=lines['floor_outline'].centroid
            lines={k:affinity.rotate(v,180,origin=origin) for k,v in lines.items()}
            original_rotation=180
        if any(p.is_empty or not p.is_valid for p in lines.values()): raise ValueError('户型三类线无效：'+code)
        result.append(dict(code=code, lines=lines, area_mid_m2=(lo+hi)/2, indoor_area_m2=u['area_sqm_nei'],
                           source_rotation_deg=original_rotation,combination_notes=u['combination_notes'], geometry_status=u['geometry_status']))
    return result


def assemble(unit, typology='T3', core_w=3., core_d=3., butterfly=False, wing_units=None):
    if butterfly or typology == 'T2':
        from .unitlib_v16 import assemble_tower
        return assemble_tower(unit, typology, core_w, core_d, wing_units)
    """十字四象限/镜像夹核；核为闭合接口的十字或矩形占位，不扩大户型。"""
    if typology not in ('T4','T3','S2','S4','S6'): raise ValueError('建筑类型须为 T4 或 S2')
    floor = unit['lines']['floor_outline']
    x0,y0,x1,y1 = floor.bounds
    w,d = x1-x0,y1-y0
    # 所有套保留南向，东西镜像；T4 是十字四户，不采用改变南向的风车旋转。
    slots = [(0,0,False),(w+core_w,0,True)]
    if typology == 'T4':
        slots += [(0,d+core_d,False),(w+core_w,d+core_d,True)]
        core = unary_union([box(w,0,w+core_w,2*d+core_d),box(0,d,2*w+core_w,d+core_d)])
    else:
        core = box(w,0,w+core_w,max(d,core_d))
    if typology == 'T3':
        # 三户齐南，后侧共用横向交通核与中央后伸核形成T形占位。
        slots=[(i*w,0,bool(i%2)) for i in range(3)]
        core=unary_union([box(0,d,3*w,d+core_d),box(1.5*w-core_w/2,d,1.5*w+core_w/2,d+2*core_d)])
    elif typology in ('S4','S6'):
        count=int(typology[1:]);slots=[];cores=[]
        for j in range(count//2):
            offset=j*(2*w+core_w)
            slots.extend([(offset,0,False),(offset+w+core_w,0,True)])
            cores.append(box(offset+w,0,offset+w+core_w,max(d,core_d)))
        core=unary_union(cores)
    placed=[]
    for i,(x,y,mirror) in enumerate(slots,1):
        def tx(poly):
            poly=affinity.translate(poly,-x0,-y0)
            if mirror: poly=affinity.scale(poly,xfact=-1,yfact=1,origin=(w/2,0))
            return affinity.translate(poly,x,y)
        lines={k:tx(g) for k,g in unit['lines'].items()}
        # 各户 SU_UNIT 的南向水平外墙（窗洞缺失），不借用 SU_FLOOR。
        coords=list(lines['unit_outline'].exterior.coords)
        candidates=[]
        from shapely.geometry.polygon import orient
        coords=list(orient(lines['unit_outline'],sign=1).exterior.coords)
        for a,b in zip(coords,coords[1:]):
            if abs(a[1]-b[1])<1e-8 and b[0]>a[0]+1e-8:
                candidates.append((b[0]-a[0],((a[0]+b[0])/2,a[1])))
        if not candidates: raise ValueError('套内线缺少南向外墙：'+unit['code'])
        window=max(candidates)[1]
        placed.append(dict(unit, unit_id=f'U{i:02d}', lines=lines, window_xy=window,
                           transform=dict(mirror_x=mirror,rotation_deg=unit.get('source_rotation_deg',0),translation_m=[x-x0,y-y0])))
    shells=[u['lines']['floor_outline'] for u in placed]
    for i,a in enumerate(shells):
        if a.intersection(core).area>1e-8 or a.boundary.intersection(core.boundary).length<.01:
            raise ValueError('套核共墙拼装失败')
        for b in shells[i+1:]:
            if a.intersection(b).area>1e-8: raise ValueError('套型重叠')
    geom=unary_union([core,*shells])
    return dict(geometry=geom,core=core,units=placed,typology=typology,width=geom.bounds[2]-geom.bounds[0],
                depth=geom.bounds[3]-geom.bounds[1],control_per_floor_m2=sum(u['area_mid_m2'] for u in placed))


def features_for(template, x, y, index, floors, band, classification, params=None):
    params=params or dict(roof_structure_m=6.,max_floors=60,binding_height_limit='屋面高度上限')
    identifier=f'B{index:03d}'
    from .north import to_world,rotate_xy
    angle=params.get('north_angle_deg',0)
    def tx(g): return affinity.translate(to_world(g,angle),x,y)
    n=len(template['units']);g=tx(template['geometry'])
    band_limit=params.get('band_height_limits_m',{}).get(band,180.) if band!='H100' else params.get('height_limit_m',180.)
    floor_limit=min(params['max_floors'],int(band_limit//3))
    binding=params['binding_height_limit'] if floor_limit==params['max_floors'] else band+'包络档屋面限高'
    props=dict(bldg_id=identifier,band=band,typology=template['typology'],floors=floors,height_m=floors*3.,
        indoor_outdoor_diff_m=params.get('indoor_outdoor_diff_m',.3),H_fire_m=floors*3+params.get('indoor_outdoor_diff_m',.3),roof_height_m=floors*3.,total_height_m=floors*3.+params['roof_structure_m'],roof_structure_m=params['roof_structure_m'],height_limited=floors==floor_limit,binding_height_limit=binding,floor_height_m=3.,north_angle_deg=angle,units_per_floor=n,unit_codes=[u['code'] for u in template['units']],
        area_midpoints_m2=[u['area_mid_m2'] for u in template['units']],
        control_gfa_m2=template['control_per_floor_m2']*floors,geometric_gfa_m2=g.area*floors,
        indoor_area_per_floor_m2=sum(u['indoor_area_m2'] for u in template['units']),efficiency=1.,
        physical_form=classification['physical_form'],spacing_form=classification['spacing_form'],area_basis=AREA_NOTE)
    result=[feature('QP_BLDG',g,**props),feature('QP_FLOOR',g,bldg_id=identifier,floors=floors),
            feature('QP_CORE',tx(template['core']),bldg_id=identifier,assumption='交通核假设，参数化闭合占位')]
    for u in template['units']:
        p=dict(bldg_id=identifier,unit_id=u['unit_id'],unit_code=u['code'],floors=floors,
               area_mid_m2=u['area_mid_m2'],indoor_area_m2=u['indoor_area_m2'],transform=u['transform'],
               window_xy=[rotate_xy(u['window_xy'],angle)[0]+x,rotate_xy(u['window_xy'],angle)[1]+y],window_normal=list(rotate_xy(u.get('window_normal',(0,-1)),angle)),
               window_assumption='窗位假设：SU_UNIT 对应主窗朝向（南/东/西）最长外墙边中点，无窗洞资料')
        result.append(feature('QP_UNIT',tx(u['lines']['unit_outline']),**p))
        for key,layer in [('floor_outline','SU_FLOOR'),('unit_outline','SU_UNIT'),('balcony_outline','SU_BALCONY')]:
            result.append(feature(layer,tx(u['lines'][key]),**p))
    return result
