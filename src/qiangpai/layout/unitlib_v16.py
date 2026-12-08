"""v1.6 opt-in tower assembly, physical storeys and 1mm acceptance.
Old assemble defaults remain v1.5c-compatible. All unit lines come from catalog.
"""
from shapely import affinity
from shapely.geometry import box
from shapely.geometry.polygon import orient
from shapely.ops import unary_union
from .unitlib import load_library

CODES = ['A1','A2','B1','B2','C1','D1','E1','F1','F2','G1','G2','H1','H2','J1','J2']

def load_v16(path, codes=None):
    codes=CODES if codes is None else codes
    if not set(codes)<=set(CODES): raise ValueError('v1.6只启用指定15套；G3/H3及其他partial禁止')
    return load_library(path,codes,allow_partial=True)

def covers_mm(envelope, geometry):
    return envelope.covers(geometry) or envelope.buffer(.001).covers(geometry)

def storeys(total):
    """First floor open; refuge at physical levels 17/33/49 (>100m).
    48m maximum between refuge levels, ground and roof.
    """
    if total<2 or total>64: raise ValueError('总层数须2–64；>60仅限屋面限高归因，实际方案仍≤60')
    refuge=[v for v in (17,33,49) if v<=total] if total*3>100 else []
    residential=[v for v in range(2,total+1) if v not in refuge]
    return dict(total_floors=total,residential_floors=len(residential),refuge_floors=len(refuge),
                open_floors=1,basement_floors=2,refuge_floor_numbers=refuge,residential_floor_numbers=residential)

def tower_form(template,height):
    return max(template['width'],template['depth'])<=40+1e-9 and height/max(template['width'],template['depth'])>1.5

def assemble_tower(unit, typology='T4', core_w=8., core_d=8., wing_units=None):
    if typology not in ('T2','T3','T4'):raise ValueError('须T2/T3/T4蝶形')
    # Rectangular shared central core, sized explicitly; no extra area is charged.
    x0,y0,x1,y1=unit['lines']['floor_outline'].bounds
    w,d=x1-x0,y1-y0
    specs=[(unit,0,False,0,0),(unit,0,True,w+core_w,0)]
    wings=wing_units or [unit,unit]
    if len(wings)!=2:raise ValueError('东西翼参数须两套（T3使用东翼）')
    rear_depth=0.
    if typology in ('T3','T4'):
        for wing,rotation,side in [(wings[1],90,'east')]+([(wings[0],-90,'west')] if typology=='T4' else []):
            a,b,c,e=wing['lines']['floor_outline'].bounds
            rw,rh=e-b,c-a
            specs.append((wing,rotation,False,w+core_w if side=='east' else w-rw,max(d,core_d)))
            rear_depth=max(rear_depth,rh)
    core=box(w,0,w+core_w,max(d,core_d)+rear_depth)
    placed=[]
    for i,(u,rotation,mirror,x,y) in enumerate(specs,1):
        lines={k:affinity.rotate(g,rotation,origin=(0,0)) for k,g in u['lines'].items()}
        a,b,c,e=lines['floor_outline'].bounds
        lines={k:affinity.translate(g,-a,-b) for k,g in lines.items()}
        if mirror:lines={k:affinity.scale(g,-1,1,origin=((c-a)/2,0)) for k,g in lines.items()}
        lines={k:affinity.translate(g,x,y) for k,g in lines.items()}
        normal={0:(0,-1),90:(1,0),-90:(-1,0)}[rotation]
        candidates=[]
        coords=list(orient(lines['unit_outline'],1).exterior.coords)
        for a,b in zip(coords,coords[1:]):
            dx,dy=b[0]-a[0],b[1]-a[1];length=(dx*dx+dy*dy)**.5
            if length and (dy/length,-dx/length)==normal:
                candidates.append((length,((a[0]+b[0])/2,(a[1]+b[1])/2)))
        if not candidates:raise ValueError('缺对应朝向外墙')
        placed.append(dict(u,lines=lines,unit_id=f'U{i:02d}',window_xy=max(candidates)[1],window_normal=normal,
                           transform=dict(rotation_deg=rotation,mirror_x=mirror,translation_m=[x,y])))
    shells=[u['lines']['floor_outline'] for u in placed]
    for i,g in enumerate(shells):
        if g.intersection(core).area>1e-8 or g.boundary.intersection(core.boundary).length<.01:raise ValueError('套核未闭合')
        if any(g.intersection(h).area>1e-8 for h in shells[i+1:]):raise ValueError('户块重叠')
    geom=unary_union([core,*shells]);a,b,c,e=geom.bounds
    # Mixed deeper rear wings may extend west of 0: normalize consistently.
    if a or b:
        geom=affinity.translate(geom,-a,-b);core=affinity.translate(core,-a,-b)
        for u in placed:
            u['lines']={k:affinity.translate(g,-a,-b) for k,g in u['lines'].items()}
            u['window_xy']=(u['window_xy'][0]-a,u['window_xy'][1]-b)
    return dict(geometry=geom,core=core,units=placed,typology=typology,width=c-a,depth=e-b,
                core_w=core_w,core_d=max(d,core_d)+rear_depth,core_area_m2=core.area,
                control_per_floor_m2=sum(u['area_mid_m2'] for u in placed))
