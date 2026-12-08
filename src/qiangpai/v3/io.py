"""Allow-listed source geometry only. Reference setbacks are never opened here."""
import json
import re
from pathlib import Path
import ezdxf
from ezdxf import path as dxfpath
from ezdxf.disassemble import recursive_decompose
from shapely.geometry import Polygon, Point, LineString, mapping
from shapely.affinity import affine_transform
import yaml
from .rules import district

class MissingSiteError(ValueError):
    pass

FORBIDDEN=('退距','退界','退道路','退红线','SETBACK','ENV_')

def load_config(path):
    path=Path(path).resolve(); cfg=yaml.safe_load(path.read_text())
    district(cfg.get('district_code'), cfg.get('old_city_authorized') is True, cfg.get('parcel_id'))
    if cfg.get('district_code') == 'old_city' and not cfg.get('authorization_basis'):
        raise ValueError('旧城授权依据必填')
    if cfg.get('use') not in ('residential','nonresidential'):raise ValueError('须明确用途假设')
    root=Path(__file__).resolve().parents[3]
    for key in ('dxf','alignment','reference'):
        if cfg.get(key):cfg[key]=str((root/cfg[key]).resolve())
    for role,names in cfg['layers'].items():
        if any(any(word in name for word in FORBIDDEN) for name in names):
            raise ValueError(f'禁止成果图层作为输入：{role}')
    return cfg

def parse_height_annotation(text):
    """Parse metres or a complete survey quality/floor code; never elevations."""
    explicit=re.findall(r'(?i)\b(Hn|Hx|H)\s*[=＝]\s*(\d+(?:\.\d+)?)(?![\d.])',text)
    if explicit:
        return [dict(raw_text=text,quality=None,floors=None,height=float(v),
                     source='explicit_H',kind=k.lower(),confidence=.95,unmatched_reason=None)
                for k,v in explicit if float(v)>0]
    code=re.fullmatch(r'\s*([a-z])([1-9]\d*)?\s*',text,re.I)
    if code:
        floors=int(code[2] or 1)
        return [dict(raw_text=text,quality=code[1].upper(),floors=floors,height=3.*floors,
                     source='floor_code',kind='floor_code',confidence=.85,unmatched_reason=None)]
    return [dict(raw_text=text,quality=None,floors=None,height=None,source='unparsed',kind=None,
                 confidence=0.,unmatched_reason='疑似标高，不能作为建筑高度' if re.search(r'标高|±|^[+-]?\d+(?:\.\d+)?$',text.strip()) else '非完整层数代码或显式高度')]


def selected_markers(markers):
    explicit=[m for m in markers if m['kind'] in ('hn','h','hx')]
    # All explicit values remain evidence: different H/Hn/Hx cannot silently agree.
    return explicit or [m for m in markers if m['kind']=='floor_code']


def height_from_text(texts):
    markers=selected_markers([m for t in texts for m in parse_height_annotation(t)])
    vals=[(m['kind'],m['height']) for m in markers]
    if not vals:return None,'unknown',[]
    heights={v for _,v in vals}
    return (next(iter(heights)) if len(heights)==1 else None), ('known' if len(heights)==1 else 'multiple_spatial_resolution_required'),vals


def attach_height_evidence(buildings,texts):
    diagnostics=[]
    for b in buildings:
        spatial=[(p,t) for p,t in texts if b['geometry'].covers(p)]
        evidence=[]
        for p,t in spatial:
            owners=[o['id'] for o in buildings if o['geometry'].covers(p)]
            for item in parse_height_annotation(t):
                m=dict(item,point=[p.x,p.y],text=t,matched_building_ids=owners,
                       match_method='polygon_covers',on_boundary=b['geometry'].boundary.covers(p))
                if len(owners)>1:m['confidence']=min(m['confidence'],.6)
                evidence.append(m)
        markers=selected_markers(evidence)
        h,status,_=height_from_text([t for _,t in spatial])
        reasons=[]
        if h is None:reasons.append('同一轮廓多个不同高度，按文字位置条件分区' if markers else '轮廓内无可解析高度标注')
        if any(m['height'] is None for m in evidence):reasons.append('轮廓内含无法解析文字/疑似标高')
        if len(spatial)>1:
            reasons.append('轮廓内多文字')
            for m in evidence:m['confidence']=min(m['confidence'],.7)
        if len({m['height'] for m in markers})>1:
            for m in markers:m['confidence']=min(m['confidence'],.5)
        b.update(height=h,height_status=status,height_markers=markers,height_evidence=evidence,
                 texts=[t for _,t in spatial],match_confidence=min((m['confidence'] for m in evidence),default=0.),
                 unmatched_reason='；'.join(reasons) or None)
    for p,t in texts:
        parsed=parse_height_annotation(t)
        owners=[b['id'] for b in buildings if b['geometry'].covers(p)]
        if not owners or any(m['height'] is None for m in parsed):
            diagnostics.append(dict(point=[p.x,p.y],raw_text=t,matched_building_ids=owners,match_confidence=0. if not owners else min(m['confidence'] for m in parsed),
                                    reason='文字未落入任何房屋轮廓' if not owners else '无法解析/疑似标高',evidence=parsed))
    return diagnostics

def read_inputs(cfg):
    factor={'m':1.,'mm':.001}[cfg['units']]
    doc=ezdxf.readfile(cfg['dxf']); sites=[]; roads=[]; blocks=[]; buildings=[]; texts=[]; notes=[]
    for e in recursive_decompose(doc.modelspace()):
        typ=e.dxftype(); layer=e.dxf.layer; handle=e.dxf.get('handle') or 'virtual'
        if typ in ('TEXT','MTEXT'):
            # Height text is spatially joined, excluding result annotations.
            if any(word in layer for word in FORBIDDEN):continue
            text=e.plain_text() if typ=='MTEXT' else e.dxf.text
            p=e.dxf.insert
            texts.append((Point(p.x*factor,p.y*factor),text))
        roles=[r for r,names in cfg['layers'].items() if layer in names]
        if not roles or typ not in ('LWPOLYLINE','POLYLINE','LINE','ARC','SPLINE'):continue
        pts=[(p.x*factor,p.y*factor) for p in dxfpath.make_path(e).flattening(.01/factor)]
        if len(pts)<2:continue
        closed=bool(getattr(e,'closed',False) or getattr(e,'is_closed',False)) or pts[0]==pts[-1]
        poly=Polygon(pts) if closed and len(pts)>=3 else None
        if poly is not None and (not poly.is_valid or poly.area==0):
            notes.append(f'{layer}/{handle} 无效闭合轮廓已排除');continue
        for role in roles:
            if role=='site' and (not cfg.get('site_handle') or handle==cfg['site_handle']):
                if poly is not None:
                    sites.append(poly)
                    # Retain source edge IDs separately from arc tessellation.
                    if typ=='LWPOLYLINE':
                        raw=[(float(x)*factor,float(y)*factor) for x,y in e.get_points('xy')]
                        cfg['_source_bulges']=[float(v[4]) for v in e.get_points()]
                    elif typ=='POLYLINE': raw=[(v.dxf.location.x*factor,v.dxf.location.y*factor) for v in e.vertices]
                    else: raw=list(poly.exterior.coords)[:-1]
                    cfg['_source_site_vertices']=raw
                    cfg['_edge_proxy']=Polygon(raw)
            elif role=='neighbors':
                if poly is not None:buildings.append(dict(id=handle,geometry=poly))
                else:notes.append(f'邻楼{handle}未闭合，未自动补线')
            elif role=='roads':
                if cfg.get('road_semantics')=='blocks' and poly is None:
                    notes.append(f'街坊{handle}未闭合，排除');continue
                if poly is not None and cfg.get('road_semantics')=='blocks':blocks.append(poly)
                if closed and pts[-1]!=pts[0]:pts.append(pts[0])
                roads.extend((handle,LineString([a,b])) for a,b in zip(pts,pts[1:]) if a!=b)
    if len(sites)!=1:raise MissingSiteError(f'需唯一确认用地闭合边界，找到 {len(sites)} 个；用 YAML site_handle 消歧')
    cfg['_text_diagnostics']=attach_height_evidence(buildings,texts)
    if not roads:notes.append('缺规划道路红线对：无法确定道路退让，结果仅为条件性下限')
    if not buildings:notes.append('缺邻楼轮廓/高度：L未知')
    return sites[0],roads,blocks,buildings,notes

def to_output(geom,cfg):
    if not cfg.get('alignment'):return geom
    a=json.loads(Path(cfg['alignment']).read_text())['a_to_c']; s=a['scale']; r=a['R']; t=a['t']
    # Input geometry already in metres; alignment translation was supplied in mm.
    return affine_transform(geom,[s*r[0][0],s*r[0][1],s*r[1][0],s*r[1][1],t[0]/1000,t[1]/1000])

def write_json(path,obj):
    Path(path).write_text(json.dumps(obj,ensure_ascii=False,indent=2,allow_nan=False),encoding='utf8')

def export(site,envs,roads,buildings,cfg,out):
    features=[]
    def add(layer,geom,**props):
        features.append(dict(type='Feature',properties=dict(layer=layer,**props),geometry=mapping(to_output(geom,cfg))))
    add('SITE_BOUNDARY',site,parcel_id=cfg['parcel_id'],source_edge_vertices=[list(to_output(Point(p),cfg).coords)[0] for p in cfg.get('_source_site_vertices',list(site.exterior.coords)[:-1])])
    for r in roads:
        if r.get('near') is not None:
            for side in ('near','far'):add('ROAD_EDGE',r[side],edge_id=r['edge_id'],side=side,W_m=r['W_m'],road_dist_m=r['road_dist_m'])
    for b in buildings:add('NEIGHBOR_BLDG',b['geometry'],neighbor_id=b['id'],height_m=b['height'],height_status=b['height_status'],height_evidence=b['height_evidence'])
    for band,geom in envs.items():add('ENV_'+band,geom,district_code=cfg['district_code'],disclaimer='方案示意，非报批')
    write_json(out/'envelopes.geojson',dict(type='FeatureCollection',coordinate_space='c metres' if cfg.get('alignment') else 'source metres',features=features))
    doc=ezdxf.new('R2010');doc.units=6
    for name in ['SITE_BOUNDARY','ROAD_EDGE','NEIGHBOR_BLDG',*['ENV_'+b for b in envs]]:doc.layers.new(name)
    from shapely.geometry import shape
    def draw(g,layer):
        if g.is_empty:return
        if g.geom_type=='Polygon':
            for ring in [g.exterior,*g.interiors]:doc.modelspace().add_lwpolyline(list(ring.coords)[:-1],close=True,dxfattribs={'layer':layer})
        elif g.geom_type=='LineString':doc.modelspace().add_lwpolyline(list(g.coords),dxfattribs={'layer':layer})
        else:
            for part in g.geoms:draw(part,layer)
    for f in features:draw(shape(f['geometry']),f['properties']['layer'])
    doc.saveas(out/'envelopes.dxf')
