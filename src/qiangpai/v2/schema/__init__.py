"""Portable JSON schemas and validation for downstream stages."""
from shapely.geometry import shape

SCHEMAS={
 'site_input':dict(type='object',required=['project_id','crs','unit','north_angle_deg','region_pack','district_code','site_redline','road_redlines','neighbors','special_setbacks']),
 'indicators':dict(type='object',required=['density_max','green_ratio_min','height_limit_m','excluded_floors','typology_prefs'],anyOf=[dict(required=['far']),dict(required=['gfa_total'])]),
 'site_conditions':dict(type='object',required=['type','features']),
 'checks':dict(type='object',required=['check_id','对象A','对象B','关系类型','规范条文/单格','要求值','实测值','结论','备注'])
}

for schema in SCHEMAS.values():
    schema['$schema']='https://json-schema.org/draft/2020-12/schema'
    schema['$comment']='方案示意，非报批'


def validate(kind,data):
    if kind not in SCHEMAS:raise ValueError('未知schema '+kind)
    if not isinstance(data,dict):raise ValueError('必须是object')
    for key in SCHEMAS[kind]['required']:
        if key not in data:raise ValueError(kind+' 缺 '+key)
    if kind=='site_input':
        if data['unit']!='m':raise ValueError('内部仅m')
        g=shape(data['site_redline']['geom'])
        if g.geom_type!='Polygon' or not g.is_valid or g.is_empty:raise ValueError('红线须有效面')
        for b in data['neighbors']:
            for key in ('height_for_spacing_m','height_for_aviation_m','height_status','height_source_fields'):
                if key not in b:raise ValueError('邻栋缺 '+key)
    elif kind=='indicators':
        from qiangpai.v2.indicators import validate as indicators
        indicators(data)
    elif kind=='site_conditions':
        if data['type']!='FeatureCollection':raise ValueError('须FeatureCollection')
        for f in data['features']:
            if not shape(f['geometry']).is_valid:raise ValueError('约束几何无效')
            for key in ('rule_ref','measured_from'):
                if not f['properties'].get(key):raise ValueError('约束缺 '+key)
    return data
