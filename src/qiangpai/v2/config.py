from pathlib import Path
import yaml


def load(project):
    root = Path(project).resolve()
    result = {}
    for name in ('ingest_request', 'site', 'indicators', 'special_setbacks'):
        value = yaml.safe_load((root/(name+'.yaml')).read_text(encoding='utf-8'))
        result[name] = value.get(name, value) if isinstance(value, dict) else value
    request=result['ingest_request']
    for key in ('files','units','crs','control_points','layer_map'):
        if key not in request:raise ValueError('ingest_request缺 '+key)
    if not request['files'] or request['units'] not in ('auto','mm','m'):raise ValueError('files/units无效')
    if not request['crs'].get('target'):raise ValueError('crs.target缺失')
    for file in request['files']:
        if not file.get('role') or not file.get('path'):raise ValueError('files须path/role')
        if Path(file['path']).name not in request['layer_map']:raise ValueError('每张DXF须显式layer_map，禁止猜层')
    if not result['site'].get('project_name'):

        raise ValueError('project_name 必须由用户配置')
    tiers=result['site'].get('height_tiers')
    if not tiers or any(not isinstance(h,(int,float)) or h<=0 for h in tiers.values()):
        raise ValueError('height_tiers须配置正数高度档')
    if tiers != result['site']['height_references']:
        raise ValueError('height_tiers与height_references须一致')
    return result
