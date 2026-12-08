"""红线外北侧既有建筑补算。无逐户资料时只报假设窗代理，绝不推造真实户数。"""
import math
from pathlib import Path
import numpy as np
from shapely.geometry import shape,Point
from shapely.ops import unary_union
from shapely.geometry.polygon import orient
from qiangpai.layout.common import read_json,write_json,write_csv
from qiangpai.layout.north import to_north,to_world,rotate_xy
from .service import validate_params,neighbor_obstacles
from .solar import sun_vectors
from .raycast import compile_obstacle,visible_minutes,qualifying_intervals


def run_offsite_north(geojson_path,output_dir,edge_controls_path=None):
    data=read_json(geojson_path);out=Path(output_dir);out.mkdir(parents=True,exist_ok=True)
    angle=data.get('properties',{}).get('north_angle_deg',0)
    p=validate_params(dict(edge_controls_path=str(edge_controls_path) if edge_controls_path else None))
    _,height_records,excluded,_=neighbor_obstacles(data,p)
    heights={r['neighbor_id']:r['height_m'] for r in height_records}
    site=to_north(shape(next(f['geometry'] for f in data['features'] if f['properties']['layer']=='SITE_BOUNDARY')),angle)
    neighbors=[f for f in data['features'] if f['properties']['layer']=='NEIGHBOR_BLDG']
    proposed=[compile_obstacle(shape(f['geometry']),f['properties'].get('total_height_m',f['properties']['height_m']),f['properties']['bldg_id']) for f in data['features'] if f['properties']['layer']=='QP_BLDG']
    vectors=sun_vectors(p['date'],p['latitude'],480+np.arange(480)+.5,angle)
    rows=[];points=[];inventory=[]
    for f in neighbors:
        prop=f['properties'];identifier=prop['neighbor_id'];g=shape(f['geometry']);local=to_north(g,angle)
        # 完全在红线外，且至少部分位于红线北界以上；不以拟建楼位置替代红线。
        north=not g.intersects(to_world(site,angle)) and local.bounds[3]>site.bounds[3]
        if not north:continue
        evidence=sorted(set(e.get('raw_text','') for e in prop.get('height_evidence',[])))
        use='住宅' if any('住宅' in v for v in evidence) else '酒店（非住宅）' if any('酒店' in v for v in evidence) else '用途无法确认'
        inventory.append(dict(neighbor_id=identifier,use=use,height_m=heights.get(identifier),evidence=evidence))
        if identifier not in heights:continue
        # 分区高度维持既有几何。按外墙最长南向边中点取一个假设窗；每3m一层仅为代理。
        polys=list(local.geoms) if local.geom_type=='MultiPolygon' else [local]
        edges=[]
        for poly in polys:
            coords=list(orient(poly,sign=1).exterior.coords)
            for a,b in zip(coords,coords[1:]):
                dx,dy=b[0]-a[0],b[1]-a[1]
                if dx>0 and abs(dy)<=abs(dx):edges.append((math.hypot(dx,dy),a,b))
        if not edges:continue
        _,a,b=max(edges);mid=((a[0]+b[0])/2,(a[1]+b[1])/2)
        length=math.dist(a,b);normal=rotate_xy(((b[1]-a[1])/length,-(b[0]-a[0])/length),angle)
        pos=to_world(Point(mid),angle);xy=(pos.x+normal[0]*.001,pos.y+normal[1]*.001)
        # 分区/重复邻栋非独立实体；排除同源及与受测体面重叠的重复代理，避免伪自遮挡。
        others=[]
        for n in neighbors:
            q=n['properties'];ng=shape(n['geometry'])
            if q['neighbor_id'] not in heights or q['neighbor_id'].split(':')[0]==identifier.split(':')[0] or ng.intersection(g).area>1e-6:continue
            others.append(compile_obstacle(ng,heights[q['neighbor_id']],q['neighbor_id']))
        failures=baseline_failures=new_failures=0;count=max(1,int(heights[identifier]//3))
        for floor in range(1,count+1):
            point=(*xy,(floor-1)*3+.9)
            baseline=qualifying_intervals(visible_minutes(point,normal,vectors,others))[0]
            after=qualifying_intervals(visible_minutes(point,normal,vectors,others+proposed))[0]
            failures+=after<180;baseline_failures+=baseline<180;new_failures+=baseline>=180 and after<180
            points.append(dict(neighbor_id=identifier,floor_proxy=floor,x=xy[0],y=xy[1],z=point[2],baseline_minutes=baseline,with_proposal_minutes=after,passed=after>=180,window_assumption='分区最长南向外墙中点；3m层高、每层一个窗代理；非真实户数'))
        rows.append(dict(neighbor_id=identifier,use=use,height_m=heights[identifier],sampled_window_proxies=count,baseline_failed_proxies=baseline_failures,failed_window_proxies=failures,new_failed_proxies=new_failures,failed_households=None,reason='无逐户窗位/户数，无法换算不达标户数；高度分区并非独立住宅栋'))
    summary=dict(north_angle_deg=angle,confirmed_residential_count=sum(r['use']=='住宅' for r in inventory),buildings=rows,inventory=inventory,excluded_unknown_heights=excluded,
                 assumptions=['北侧已知建筑按NEIGHBOR_BLDG高度分区逐项列出；57ED/57EE标注酒店，且几何重叠，不合计为独立栋或住宅户数','窗位假设：南向外墙最长边中点；层高3m，每层一代理窗；不能核实真实不达标户数','全部拟建楼按含构架总高遮挡；同时报原状与建成后，增量影响单列','既有楼互遮挡排除同源及重叠重复几何；非审定日照结论'])
    write_json(out/'summary.json',summary)
    write_csv(out/'building_summary.csv',list(rows[0]) if rows else ['neighbor_id'],rows)
    write_csv(out/'window_proxies.csv',list(points[0]) if points else ['neighbor_id'],points)
    return summary
