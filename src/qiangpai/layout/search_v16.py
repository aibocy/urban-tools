"""v1.6 deterministic row beam; incremental adaptation of target.search (v1.5c)."""
import math
import numpy as np
from shapely import affinity
from shapely.prepared import prep
from .geometry import classify
from .north import to_north,to_world,rotate_xy
from .target import fire_requirement,pair_requirement,pair_cell,pair_relation,width_valid
from .unitlib_v16 import storeys,tower_form

def search(templates,envelopes,p):
    """整排骨架有限枚举+束搜索；同排混型前后对齐，高层从北向南递降。"""
    check=p.pop('_suncheck');incumbent=p.pop('_incumbent',[]);angle=p['north_angle_deg']
    from .obstacles import load_obstacles,obstacle_rows
    fixed=load_obstacles(p.get('fixed_obstacles',[]))
    envs={k:to_north(v,angle) for k,v in envelopes.items()}
    prepared_envs={k:prep(v.buffer(.001)) for k,v in envs.items()}
    attempts=[];beam=[];best=[];best_gfa=0.;counts={'valid_calls':0,'sun_calls':0}
    classification_cache={}
    def gross(items):return sum(b['template']['control_per_floor_m2']*storeys(b['floors'])['residential_floors'] for b in items)
    def item(t,f,band,x,y,row):
        key=(id(t),f)
        if key not in classification_cache:classification_cache[key]=classify(t,f*3,f,0)
        return dict(template=t,x=x,y=y,geometry=affinity.translate(t['geometry'],x,y),floors=f,band=band,
                    indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'],total_height_m=f*3+p['roof_structure_m'],classification=classification_cache[key],row_index=row)
    def valid(items,check_sun=False):
        counts['valid_calls']+=1
        ck='building_count_'+str(len(items));counts[ck]=counts.get(ck,0)+1
        if check_sun:counts['sun_calls']+=1
        if len(items)>p['max_buildings']:return False
        if any(a['row_index']<b['row_index'] and a['floors']<=b['floors'] for a in items for b in items):return False
        if p.get('strict_towers') and any(not tower_form(b['template'],b['floors']*3) for b in items):return False
        if p['relax_constraint']!='width' and not width_valid(items,p):return False
        for i,a in enumerate(items):
            if not prepared_envs[a['band']].covers(a['geometry']):return False
            world_geometry=to_world(a['geometry'],angle)
            if not p.get('ignore_substation') and any(not r['passed'] for r in obstacle_rows(world_geometry,a['floors'],fixed,p['indoor_outdoor_diff_m'])):return False
            for b in items[i+1:]:
                if a['geometry'].intersection(b['geometry']).area>1e-8:return False
                required=fire_requirement(a,b) if p['relax_constraint']=='spacing' else pair_requirement(a,b)[0]
                if a['geometry'].distance(b['geometry'])+1e-8<required:return False
        if check_sun and p['relax_constraint']!='sunlight':
            world=[dict(b,geometry=to_world(b['geometry'],angle),north_angle_deg=angle) for b in items]
            if not check(world):return False
        return True
    def row_options(t,f,band,old,row):
        from shapely.geometry import LineString
        from .common import polygons
        env=envs[band];x0,y0,x1,y1=env.bounds
        # 明确的v1.5b A/B对照保留三栋产品，允许整排重新落位。
        scheme=p.get('comparison_scheme')
        if scheme:
            if row==0 and not (t['typology']=='S6' and t['units'][0]['code']=='E1' and f==60):return
            if row==1 and not (t['typology']=='S2' and t['units'][0]['code']=='E1' and f==16):return
            if row>1:return
        # 同排须前后齐平；仅拼深度相同的产品，保留不同宽度/户型/高度。
        peers=[v for v in templates if abs(v['depth']-t['depth'])<1e-8]
        compositions=[(t,)]
        for v in peers:
            compositions.append((t,v))
            if t is v:compositions.append((t,v,v))
        for composition in compositions:
            specs=[(v,f,band) for v in composition]
            variants=[specs]
            if len(specs)==2 and f>=10:
                variants.append([specs[0],(specs[1][0],min(8 if p['comparison_scheme']=='A' else 9,f),'H60')])
            for specs in variants:
                if scheme and row==0 and len(specs)!=1:continue
                if scheme and row==1 and not (len(specs)==2 and specs[1][0]['typology']=='S6' and specs[1][0]['units'][0]['code']=='E1' and specs[1][1]==(8 if scheme=='A' else 9)):continue
                dummy=[item(v,n,h,0,0,row) for v,n,h in specs]
                if p.get('strict_towers') and any(not tower_form(a['template'],a['floors']*3) for a in dummy):continue
                if len(old)+len(dummy)>p['max_buildings']:continue
                if p['relax_constraint']!='width' and not width_valid(old+dummy,p):continue
                offsets=[0.]
                for left,right in zip(dummy,dummy[1:]):
                    probe=dict(right,geometry=affinity.translate(right['geometry'],left['template']['width']+1,0))
                    side=fire_requirement(left,right) if p['relax_constraint']=='spacing' else pair_requirement(left,probe)[0]
                    offsets.append(offsets[-1]+left['template']['width']+side)
                span=offsets[-1]+specs[-1][0]['width']
                if span>x1-x0+.01:continue
                if old:
                    top=min(b['geometry'].bounds[1] for b in old)
                    # 与北侧所有楼按正面控制格求排距；最终逐对核距离。
                    gaps=[]
                    for a in dummy:
                        for b in old:
                            probe=dict(a,geometry=affinity.translate(a['geometry'],b['geometry'].centroid.x-a['template']['width']/2,top-t['depth']-1))
                            gaps.append(fire_requirement(probe,b) if p['relax_constraint']=='spacing' else pair_requirement(probe,b)[0])
                    gap=max(gaps)
                    if not math.isfinite(gap):continue
                    tops=[top-gap-extra for extra in (range(0,9) if scheme else (0,4,8))]
                    if p['relax_constraint']=='spacing' and p.get('spacing_gap_schedule')=='expanded':
                        original=[]
                        for a in dummy:
                            for b in old:
                                probe=dict(a,geometry=affinity.translate(a['geometry'],b['geometry'].centroid.x-a['template']['width']/2,top-t['depth']-1))
                                value=pair_requirement(probe,b)[0]
                                if math.isfinite(value):original.append(value)
                        if original:
                            rule_gap=max(original)
                            tops.extend(top-rule_gap-extra for extra in (0,4,8))
                            tops.extend(top-value for value in np.arange(gap,rule_gap+8.01,4))
                        tops=sorted(set(tops),reverse=True)
                else:tops=[y1-inset for inset in p['row_north_insets_m']]
                for top in tops:
                    y=top-t['depth']
                    if y<y0-.01:continue
                    samples=[y+1e-6,top-1e-6,(y+top)/2]
                    for poly in polygons(env):
                        samples.extend(v[1] for v in poly.exterior.coords if y+1e-6<v[1]<top-1e-6)
                    left,right=x0,x1
                    for sy in samples:
                        cut=env.intersection(LineString([(x0-1,sy),(x1+1,sy)]))
                        if cut.is_empty:left,right=1,0;break
                        left=max(left,cut.bounds[0]);right=min(right,cut.bounds[2])
                    if right-left<span-1e-8:continue
                    starts=[left+(right-left-span)*fraction for fraction in p['row_anchor_fractions']]
                    if old:starts.extend(b['geometry'].bounds[0] for b in old)
                    for x in sorted(set(starts)):
                        yield [item(v,n,h,x+dx,y,row) for (v,n,h),dx in zip(specs,offsets)]
    # 同一骨架框架枚举北排高度与南排产品；束宽与候选范围全部留在params。
    for f in p['high_floor_schedule']:
        if f<20 or f>p['max_floors']:continue
        for t in templates:
            if p.get('strict_towers') and not tower_form(t,f*3):continue
            if p['typology']=='T3' and t['typology']!='T3':continue
            if p['typology']=='S2' and t['typology']!='S2':continue
            for row in row_options(t,f,'H100',[],0):
                if valid(row):beam.append(row)
    if not beam:raise ValueError('行列式骨架未找到满足全部启用约束的北排；未输出默认方案')
    def prune(states):
        unique={tuple((b['template']['typology'],tuple(u['code'] for u in b['template']['units']),b['floors'],b['x'],b['y']) for b in state):state for state in states}
        ordered=sorted(unique.values(),key=lambda v:(-gross(v),len(v),tuple((-b['y'],b['x']) for b in v)))
        accepted=[]
        for state in ordered:
            if valid(state,check_sun=True):accepted.append(state)
            if len(accepted)>=p['row_beam_width']:break
        return accepted
    beam=prune(beam)
    if not beam:raise ValueError('北排行列式骨架日照筛选无可行解')
    best=beam[0];best_gfa=gross(best)
    attempts.append(dict(stage='北排',max_gfa_m2=best_gfa,survivors=len(beam)))
    print('v1.6 北排',best_gfa,'束',len(beam),flush=True)
    for rownum,(band,ceiling) in enumerate([('H60',60 if p.get('raise_south') else 19),('H24',60 if p.get('raise_south') else 8)],1):
        expanded=list(beam)
        for old in beam:
            for t in templates:
                if t['typology']=='T3' and p['typology']=='S2':continue
                for f in p['row_floor_schedules']['middle' if rownum==1 else 'south']:
                    if (p['comparison_scheme']=='A' and f==9) or f>min(ceiling,p['max_floors']) or f>=min(b['floors'] for b in old):continue
                    active_band='H100' if f>=20 else ('H24' if rownum==2 and f<=8 else 'H60')
                    if p.get('strict_towers') and (f>=min(b['floors'] for b in old) or not tower_form(t,f*3)):continue
                    for row in row_options(t,f,active_band,old,rownum):
                        new=old+row
                        if valid(new):expanded.append(new)
        beam=[]
        for count in sorted(set(len(set(b['row_index'] for b in state)) for state in expanded)):
            group=[state for state in expanded if len(set(b['row_index'] for b in state))==count]
            beam.extend(prune(group))
            # 为第三排保留低中排分支，不能让两排即时计容把它们全部挤掉。
            if rownum==1 and count==2:
                for ceiling in (12,9,8,6,4):
                    diverse=[state for state in group if max(b['floors'] for b in state if b['row_index']==1)<=ceiling]
                    if diverse:beam.extend(prune(diverse)[:p.get('row_height_diversity_reserve',6)])
        beam=list({tuple((id(b['template']),b['floors'],b['x'],b['y']) for b in state):state for state in beam}.values())
        winner=max(beam,key=gross)
        if gross(winner)>best_gfa:best=winner;best_gfa=gross(best)
        attempts.append(dict(stage=band,geometric_candidates=len(expanded),three_row_geometric_candidates=sum(len(set(b['row_index'] for b in state))==3 for state in expanded),max_gfa_m2=best_gfa,survivors=len(beam),three_row_states=sum(len(set(b['row_index'] for b in state))==3 for state in beam)))
        print('v1.6',band,best_gfa,'束',len(beam),flush=True)
    if incumbent and valid(incumbent,check_sun=True) and gross(incumbent)>best_gfa:
        best=incumbent;best_gfa=gross(incumbent)
        attempts.append(dict(stage='保留全约束可行基线',max_gfa_m2=best_gfa))
    # 返回世界坐标，逐栋记录唯一北向；template坐标仍为北向局部坐标。
    result=[]
    for b in best:
        x,y=rotate_xy((b['x'],b['y']),angle)
        result.append(dict(b,x=x,y=y,geometry=to_world(b['geometry'],angle),north_angle_deg=angle))
    attempts.append(dict(stage='enumeration_totals',**counts))
    return result,attempts,best_gfa


def make_suncheck(source,paths,north_angle_deg=0):
    """首个住宅物理层2层窗高3.9m为所有住宅层最不利窗高；固定棱柱下可见时间随高度单调不减。
    每次加楼重查所有首层窗；不排除本楼、不抬窗，分钟片和5分钟短段筛选与全层一致。
    """
    from qiangpai.sunlight.service import validate_params,neighbor_obstacles
    from qiangpai.sunlight.solar import sun_vectors
    from qiangpai.sunlight.raycast import compile_obstacle,visible_minutes,qualifying_intervals
    sp=validate_params({'edge_controls_path':str(paths['edge_controls_path'])})
    neighbors,_,_,_=neighbor_obstacles(source,sp)
    vectors=sun_vectors(sp['date'],sp['latitude'],480+(np.arange(480)+.5),north_angle_deg)
    neighbor_cache={};obstacle_cache={};pair_cache={}
    def check(buildings):
        obstacles=[]
        for b in buildings:
            key=(b['geometry'].wkb,b['total_height_m'])
            if key not in obstacle_cache:obstacle_cache[key]=compile_obstacle(b['geometry'],b['total_height_m'],'方案楼栋')
            obstacles.append((key,obstacle_cache[key]))
        for b in buildings:
            for u in b['template']['units']:
                from shapely.geometry import Point
                # 窗位与楼体采用同一个北向变换。
                pos=to_world(Point(u['window_xy']),north_angle_deg)
                # search筛选时x/y仍为局部坐标，先旋转平移向量。
                tx,ty=rotate_xy((b['x'],b['y']),north_angle_deg)
                xy=(pos.x+tx,pos.y+ty);point=(*xy,3.9)
                nkey=(xy,tuple(u.get('window_normal',(0,-1))))
                if nkey not in neighbor_cache:neighbor_cache[nkey]=visible_minutes(point,rotate_xy(u.get('window_normal',(0,-1)),north_angle_deg),vectors,neighbors)
                mask=neighbor_cache[nkey].copy()
                if qualifying_intervals(mask)[0]<180:return False
                for key,o in obstacles:
                    cachekey=(nkey,key)
                    if cachekey not in pair_cache:pair_cache[cachekey]=visible_minutes(point,rotate_xy(u.get('window_normal',(0,-1)),north_angle_deg),vectors,[o])
                    mask &= pair_cache[cachekey]
                    if qualifying_intervals(mask)[0]<180:return False
        return True
    return check
