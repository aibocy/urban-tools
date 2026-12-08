from copy import deepcopy
import math

DEFAULT_PREFS=dict(units_per_core=[4],unit_filter=dict(codes=[],area_bands=[]),form=['tower'],floors_pref=dict(min=None,max=None),height_pref_m=None,mix_ratio=None)


def validate(data, aviation_height_m=None):
    d=deepcopy(data)
    d['disclaimer']='方案示意，非报批'
    for key in ('density_max','green_ratio_min','height_limit_m','excluded_floors'):
        if key not in d:raise ValueError('指标缺字段 '+key)
    if 'far' not in d and 'gfa_total' not in d:raise ValueError('far/gfa_total至少一个')
    for key in ('density_max','green_ratio_min'):
        if not isinstance(d[key],(float,int)) or not 0<=d[key]<=1:raise ValueError(key+'须在0..1')
    for key in ('height_limit_m','far','gfa_total'):
        if key in d and (not isinstance(d[key],(int,float)) or not math.isfinite(d[key]) or d[key]<=0):raise ValueError(key+'须正数')
    for key in ('refuge','pilotis','basement'):
        if not isinstance(d['excluded_floors'].get(key),bool):raise ValueError('excluded_floors.'+key)
    d.setdefault('gfa_tolerance',.01)
    if not 0<=d['gfa_tolerance']<1:raise ValueError('gfa_tolerance无效')
    supplied=d.get('typology_prefs',{})
    if not isinstance(supplied,dict):raise ValueError('typology_prefs须对象')
    prefs=deepcopy(DEFAULT_PREFS)
    for key,value in supplied.items():
        if key in ('unit_filter','floors_pref') and isinstance(value,dict):prefs[key].update(value)
        else:prefs[key]=value
    prefs['used_default']=not bool(supplied)
    prefs['defaulted_fields']=sorted(set(DEFAULT_PREFS)-set(supplied))
    limit=min(d['height_limit_m'],aviation_height_m if aviation_height_m is not None else d['height_limit_m'])
    if prefs['height_pref_m'] is not None and not 0<prefs['height_pref_m']<=limit:raise ValueError('height_pref_m超过限高/航限')
    if not prefs['units_per_core'] or not prefs['form'] or any(v not in ('tower','slab') for v in prefs['form']):raise ValueError('楼型偏好无效')
    if not isinstance(prefs['unit_filter'],dict) or any(not isinstance(prefs['unit_filter'].get(k),list) for k in ('codes','area_bands')):raise ValueError('unit_filter须codes/area_bands数组')
    if any(type(v) is not int or v<=0 for v in prefs['units_per_core']):raise ValueError('units_per_core须正整数数组')
    if not isinstance(prefs['floors_pref'],dict):raise ValueError('floors_pref须对象')
    lo,hi=(prefs['floors_pref'].get(k) for k in ('min','max'))
    if any(v is not None and (type(v) is not int or v<=0) for v in (lo,hi)) or (lo is not None and hi is not None and lo>hi):raise ValueError('floors_pref范围无效')
    d['typology_prefs']=prefs
    return d


def precheck(site_area, buildables, indicators, cfg, aviation_height_m=None, strict_buildables=None):
    target=indicators.get('gfa_total',indicators.get('far',0)*site_area)
    rows=[]
    for band,g in buildables.items():
        height=min(cfg['height_references'][band],indicators['height_limit_m'],aviation_height_m or indicators['height_limit_m'])
        floors=int(height//3)
        footprint=min(g.area,site_area*indicators['density_max'])
        upper=footprint*floors*cfg['standard_floor_efficiency']
        strict=min((strict_buildables or buildables)[band].area,site_area*indicators['density_max'])*floors*cfg['standard_floor_efficiency']
        green=max(0,1-footprint/site_area-cfg['road_area_estimate_m2']/site_area-cfg['hardscape_area_estimate_m2']/site_area)
        rows.append(dict(h_band=band,floors=floors,upper_gfa_m2=upper,target_gfa_m2=target,gap_m2=target-upper,
                         strict_estimate_gfa_m2=strict,optimistic_area_m2=g.area,density=footprint/site_area,green_ratio_estimate=green,green_ratio_status='估算',
                         binding_rules=['退界+特殊退让面积（未扣邻栋间距）','第五十五条建筑密度','限高/航限'],
                         standard_floor_efficiency=cfg['standard_floor_efficiency'],efficiency_status='假设'))
    best=max((r['upper_gfa_m2'] for r in rows),default=0)
    return dict(disclaimer='方案示意，非报批',bands=rows,status='明显不可行' if best<target else '上限未排除可行性；不代表可排入',
                target_gfa_m2=target,best_upper_gfa_m2=best,gap_m2=target-best,green_method='估算：红线内扣基底、道路、硬地；面积项假设且不证明绿地达标',
                blockers=['可建区×层数×标准层效率与密度上限取小'] if best<target else [])
