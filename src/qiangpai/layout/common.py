from __future__ import annotations

import csv
import json
import math
import os
from pathlib import Path

DISCLAIMER = '方案示意，非报批；未经住建部审定软件标定'
AREA_BASIS = '计容面积（按外轮廓面积×层数，含核心筒，不含阳台半计）'
REPO = Path(__file__).resolve().parents[3]


def standard_units_catalog():
    """Resolve the catalog from QP_STANDARD_UNITS (a directory) or repo data."""
    directory = os.environ.get('QP_STANDARD_UNITS')
    return (Path(directory).expanduser() if directory else REPO / 'data/standard_units').resolve() / 'catalog.json'


def read_json(path):
    try:
        return json.loads(Path(path).read_text(encoding='utf-8-sig'))
    except (OSError, ValueError) as exc:
        raise ValueError('无法读取 JSON 文件 {}：{}'.format(path, exc))


def write_json(path, data):
    Path(path).write_text(json.dumps(data, ensure_ascii=False, indent=2,
                                    allow_nan=False), encoding='utf-8')


def write_csv(path, fields, rows):
    with Path(path).open('w', encoding='utf-8-sig', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def number(value, name, minimum=0, strict=True, maximum=None):
    try:
        if isinstance(value, bool):
            raise ValueError()
        result = float(value)
    except (TypeError, ValueError):
        raise ValueError('{}须为有限数值'.format(name))
    if not math.isfinite(result) or (result <= minimum if strict else result < minimum):
        raise ValueError('{}须{}{}'.format(name, '大于' if strict else '不小于', minimum))
    if maximum is not None and result > maximum:
        raise ValueError('{}不得超过{}'.format(name, maximum))
    return result


def feature(layer, geometry, **properties):
    from shapely.geometry import mapping
    properties.update(layer=layer, disclaimer=DISCLAIMER)
    return dict(type='Feature', properties=properties, geometry=mapping(geometry))


def polygons(geometry):
    if geometry.geom_type == 'Polygon':
        yield geometry
    elif geometry.geom_type in ('MultiPolygon', 'GeometryCollection'):
        for part in geometry.geoms:
            for poly in polygons(part):
                yield poly
