import re
from qiangpai.v3.io import parse_height_annotation


def resolve(texts, conservative_height, floor_height=3., parapet=1.5):
    evidence=[]; roof=[]
    for t in texts:
        for m in parse_height_annotation(t['text']):
            if m['height'] is not None:
                evidence.append(dict(m, src_handle=t.get('handle'), position=t['position']))
        if re.search('梯屋|构架|屋顶构筑物',t['text']):
            roof.extend(float(v) for v in re.findall(r'(?:H\s*=|顶\s*[=＝]?)\s*(\d+(?:\.\d+)?)',t['text'],re.I))
    # Roof-structure labels are aviation evidence only.
    spacing_e=[e for e in evidence if not re.search('梯屋|构架|屋顶构筑物',e['raw_text'])]
    hn=[e['height'] for e in spacing_e if e['kind']=='hn'];hx=[e['height'] for e in spacing_e if e['kind']=='hx']
    single=[e['height'] for e in spacing_e if e['kind']=='h']
    floors=[e['floors'] for e in spacing_e if e['kind']=='floor_code']
    explicit_floors=[]
    for t in texts:
        explicit_floors.extend(int(v) for v in re.findall(r'(?<!\d)(\d+)\s*F\b',t['text'],re.I))
    floors=floors or explicit_floors
    if hn:values=hn;source='Hn';status='known';note='女儿墙/檐口'
    elif hx:values=[v+parapet for v in hx];source='Hx+parapet';status='inferred';note='假设：屋面加女儿墙'
    elif single:values=single;source='H';status='known';note='显式H'
    elif floors:values=[v*floor_height+parapet for v in floors];source='floors_inferred';status='inferred';note='假设：层数×层高+女儿墙；字母无数字按1层'
    else:values=[conservative_height];source='band_upper_bound';status='unknown';note='未知：取所在高度档上限'
    multi=len(set(values))>1
    if multi:note+='；多值无法仅凭文字确定实体分界，取最高值并WARN，保留位置证据'
    h=max(values)
    return dict(height_hn_m=max(hn) if hn else None,height_hx_m=max(hx) if hx else None,
                height_floors=max(floors) if floors else None,height_for_spacing_m=h,
                height_for_aviation_m=max([h,*hn,*roof]),height_source=source,height_status=status,
                height_note=note,height_values_m=sorted(set(values)),height_conflict=multi,
                height_source_fields=evidence,raw_annotations=texts)
