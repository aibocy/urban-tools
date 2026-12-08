from __future__ import annotations

from shapely.geometry import shape
from .north import to_north
from .common import AREA_BASIS, DISCLAIMER, read_json


def recompute_metrics(geojson):
    """仅依赖交付 GeoJSON 的几何和属性，不读取 catalog/params/缓存指标。"""
    from .target import fire_class
    data = geojson if isinstance(geojson, dict) else read_json(geojson)
    buildings = [f for f in data['features'] if f['properties']['layer'] == 'QP_BLDG']
    sites = [shape(f['geometry']) for f in data['features']
             if f['properties']['layer'] == 'SITE_BOUNDARY']
    if len(sites) != 1 or sites[0].area <= 0:
        raise ValueError('独立复算需要唯一有效 SITE_BOUNDARY')
    rows = []
    for f in buildings:
        p = f['properties']
        area = shape(f['geometry']).area
        rows.append(dict(bldg_id=p['bldg_id'], row_index=p.get('row_index'),floors=p['floors'], height_m=p['height_m'],
                         H_fire_m=p.get('H_fire_m',p['floors']*3+.3),fire_class=fire_class(p),roof_height_m=p.get('roof_height_m',p['height_m']),total_height_m=p.get('total_height_m',p['height_m']),height_limited=p.get('height_limited',False),binding_height_limit=p.get('binding_height_limit','旧版高度控制'),
                         units=p.get('residential_floors', p['floors']) * p['units_per_floor'], footprint_m2=area,
                         gross_floor_area_m2=sum(p['area_midpoints_m2']) * p.get('residential_floors', p['floors']) if 'area_midpoints_m2' in p else area * p['floors'],
                         width_m=to_north(shape(f['geometry']),p.get('north_angle_deg',0)).bounds[2]-to_north(shape(f['geometry']),p.get('north_angle_deg',0)).bounds[0],physical_form=p.get('physical_form'),unit_codes=p.get('unit_codes',[]),
                         geometric_gfa_m2=area * p['floors'], typology=p.get('typology','旧版示意'), band=p.get('band',''),
                         indoor_area_m2=p['indoor_area_per_floor_m2'] * p['floors'],
                         estimated_saleable_area_m2=area * p['floors'] * p['efficiency']))
    footprint = sum(r['footprint_m2'] for r in rows)
    gross = sum(r['gross_floor_area_m2'] for r in rows)
    return dict(building_count=len(rows), buildings=rows, site_area_m2=sites[0].area,
                total_units=sum(r['units'] for r in rows), footprint_m2=footprint,
                gross_floor_area_m2=gross, far=gross / sites[0].area,
                coverage=footprint / sites[0].area,
                indoor_area_m2=sum(r['indoor_area_m2'] for r in rows),
                estimated_saleable_area_m2=sum(r['estimated_saleable_area_m2'] for r in rows),
                geometric_gfa_m2=sum(r['geometric_gfa_m2'] for r in rows),
                control_gfa_m2=gross,
                area_basis=data.get('properties',{}).get('area_basis',AREA_BASIS), disclaimer=DISCLAIMER)
