from collections import Counter
from pathlib import Path
from shapely.geometry import shape
from qiangpai.v2.io import dump


def report(data,reports,roads,expected_area,out):
    site=shape(data['site_redline']['geom'])
    result=dict(disclaimer='方案示意，非报批',unit='m',units_by_file={n:r['units'] for n,r in reports.items()},crs=data['crs'],crs_status='声明，非测绘认证',
                north_angle_deg=data['north_angle_deg'],north_status=data['north_status'],redline_closed=True,redline_valid=site.is_valid,
                area_m2=site.area,expected_area_m2=expected_area,area_reconciliation='未对账' if expected_area is None else abs(site.area/expected_area-1)<=.01,
                height_sources=dict(Counter(b['height_status'] for b in data['neighbors'])),
                roads=[dict(edge_id=r['edge_id'],width_m=r['W_m'],near=r.get('near').__geo_interface__ if r.get('near') is not None else None,
                            far=r.get('far').__geo_interface__ if r.get('far') is not None else None,edge_to_near_m=r.get('road_dist_m'),measured_from='红线→道路近边；近边→远边垂距') for r in roads],
                dedupe={n:r['dedupe'] for n,r in reports.items()},warnings={n:r['warnings'] for n,r in reports.items()},measured_from='红线/建筑外轮廓')
    dump(Path(out)/'health_report.json',result)
    (Path(out)/'health_report.md').write_text('# 数据体检\n方案示意，非报批\n```json\n'+__import__('json').dumps(result,ensure_ascii=False,indent=2,sort_keys=True)+'\n```\n',encoding='utf-8')
    return result
