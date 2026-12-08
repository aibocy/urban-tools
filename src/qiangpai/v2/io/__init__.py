import json
from pathlib import Path
from shapely.geometry import mapping
from qiangpai.v2 import DISCLAIMER


def dump(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, sort_keys=True, allow_nan=False)+'\n', encoding='utf-8')


def feature(geom, **properties):
    return dict(type='Feature', geometry=mapping(geom), properties=dict(disclaimer=DISCLAIMER, **properties))


def collection(features):
    return dict(type='FeatureCollection', disclaimer=DISCLAIMER, unit='m', features=features)
