"""固定障碍物距离接口；输入单位显式换算，不改变任何包络。"""
from pathlib import Path
from shapely import affinity
from shapely.ops import unary_union
from shapely.geometry import shape,box,LineString
from .common import read_json


def load_obstacles(configs):
    result=[]
    for config in configs:
        if config['unit'] not in ('mm','m'):raise ValueError('固定障碍物单位须为mm或m')
        if config['coordinate_system']!='c_7m':raise ValueError('固定障碍物须与方案同为c_7m坐标')
        scale=.001 if config['unit']=='mm' else 1.
        data=read_json(Path(config['path']))
        geometries={f['properties']['id']:affinity.scale(shape(f['geometry']),xfact=scale,yfact=scale,origin=(0,0)) for f in data['features']}
        parts={k:geometries[k] for k in ('SUB_outline_exact','SUB_outline_mainwall','SUB_annex_N')}
        exact=unary_union(list(parts.values()))
        if not exact.is_valid or exact.is_empty:raise ValueError('固定障碍物轮廓无效')
        result.append(dict(config,geometry=exact,parts=parts,mainwall=geometries[config['comparison']],id=config['outline']))
    return result


def obstacle_rows(geometry,floors,obstacles,indoor_outdoor_diff_m=.3):
    rows=[]
    for o in obstacles:
        from .target import fire_class
        category=fire_class(dict(floors=floors,indoor_outdoor_diff_m=indoor_outdoor_diff_m))
        planning=o['highrise_distance_m'] if floors>=10 else o['multi_distance_m']
        fire={'一类高层':20.,'二类高层':15.,'多层':10.}[category]
        required=max(planning,fire)
        exact=geometry.distance(o['geometry']);mainwall=geometry.distance(o['mainwall'])
        rows.append(dict(id=o['id'],planning_required_m=planning,fire_required_m=fire,fire_class=category,component_distances_m={k:geometry.distance(g) for k,g in o['parts'].items()},required_m=required,exact_m=exact,mainwall_m=mainwall,
                         passed=exact+1e-8>=required,mainwall_passed=mainwall+1e-8>=required,
                         annex_included=True,basis='多层丙类厂房；CAD工具人20/15/10m；表3.4.1待核原表／待补依据'))
    return rows


def east_strip_report(site,envelopes,obstacles):
    """505–547m带内面积及逐0.25m水平截线的总可用宽度范围；不当作落楼证明。"""
    if not obstacles:return []
    o=obstacles[0];strip=box(505,site.bounds[1],547,site.bounds[3]);rows=[]
    for label,g in [('SITE',site),*envelopes.items()]:
        for floors,d in [(10,o['highrise_distance_m']),(8,o['multi_distance_m'])]:
            for basis,key in [('外轮廓','geometry'),('主墙线','mainwall')]:
                from qiangpai.v2.site import exclusion_buffer
                available=g.intersection(strip).difference(exclusion_buffer(o[key],d))
                widths=[]
                y=site.bounds[1]+.125
                while y<site.bounds[3]:
                    widths.append(available.intersection(LineString([(505,y),(547,y)])).length);y+=.25
                station_band=box(505,o['geometry'].bounds[1],547,o['geometry'].bounds[3])
                sections={str(y):available.intersection(LineString([(505,y),(547,y)])).length for y in (600,620,640,650)}
                rows.append(dict(boundary=label,basis=basis,required_m=d,area_m2=available.area,station_overlap_area_m2=available.intersection(station_band).area,cross_section_widths_m=sections,
                                 max_width_m=max(widths,default=0),mean_width_m=available.area/(site.bounds[3]-site.bounds[1]),
                                 nonzero_min_width_m=min((v for v in widths if v>1e-8),default=0),
                                 method='x505–547带；0.25m水平截线，宽度为多段长度和；均宽=面积/用地南北跨度；不代表可放楼宽'))
    return rows
