"""Adapter to the existing offsite sunlight checker; P1 marks protection only."""
from pathlib import Path
from shapely.geometry import shape
from qiangpai.v2.io import collection, feature, dump


def offsite_input(data, proposed_features=()):
    features=[feature(shape(data['site_redline']['geom']),layer='SITE_BOUNDARY',rule_ref='用户指认红线',measured_from='红线')]
    for b in data['neighbors']:
        if not b['sunlight_protected']:continue
        features.append(feature(shape(b['geom']),layer='NEIGHBOR_BLDG',neighbor_id=b['src_handle'],
                                height_m=b['height_for_spacing_m'],height_status=b['height_status'],
                                height_evidence=b['height_source_fields'],is_residential=b['is_residential'],sunlight_protected=True,
                                rule_ref='第三十五条及第五十五条高度定义',measured_from='邻栋外轮廓'))
    result=collection([*features,*proposed_features]);result['properties']=dict(north_angle_deg=data['north_angle_deg'],disclaimer='方案示意，非报批')
    return result


def check_offsite(data, proposed_features, output_dir):
    """P3 supplies QP_BLDG features; returns existing checker output, not invented hours."""
    from qiangpai.sunlight.offsite import run_offsite_north
    path=Path(output_dir);path.mkdir(parents=True,exist_ok=True)
    source=path/'offsite_input.geojson';dump(source,offsite_input(data,proposed_features))
    return run_offsite_north(source,path/'offsite')
