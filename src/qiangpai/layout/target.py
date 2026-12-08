"""确定性住宅目标计容搜索；硬约束内选择，不以容积率上限驱动。"""
import math
import time
import os
from pathlib import Path
import numpy as np
import yaml
from shapely import affinity
from shapely.geometry import shape
from shapely.prepared import prep
from .common import read_json,write_json,write_csv,number,DISCLAIMER
from .geometry import classify
from .north import to_north,to_world,rotate_xy
from .unitlib import load_library,assemble,features_for,AREA_NOTE
from qiangpai.v3.rules import spacing


def validate(params, paths):
    supplied=dict(params or {})
    allowed={'mode','band','target_gfa_m2','tolerance','unit_codes','typology','tower_typology','slab_typology',
             'height_limit_m','allow_partial','core_w','core_d','max_buildings','grid_step_m','seed','district_code','floor_height_m','roof_structure_m','aviation_limit_elev_m','ground_elev_m','max_total_height_m','conservative_60m','relax_constraint','redline_width_m','north_angle_deg','width_projection_offset_deg','fixed_obstacles','indoor_outdoor_diff_m','comparison_scheme'}
    if set(supplied)-allowed: raise ValueError('未知目标强排参数：'+','.join(sorted(set(supplied)-allowed)))
    p=dict(mode='unitlib_target',band='TARGET',target_gfa_m2=65000.,tolerance=.01,unit_codes=['A1','A2','B1','B2','C1','D1','E1'],
           typology='mixed',tower_typology='T3',slab_typology='S2',height_limit_m=180.,allow_partial=False,
           core_w=3.,core_d=3.,max_buildings=12,grid_step_m=4.,seed=0,district_code='other',floor_height_m=3.,roof_structure_m=6.,aviation_limit_elev_m=209.,ground_elev_m=9.7,max_total_height_m=None,conservative_60m=False,relax_constraint=None,redline_width_m=141.754,north_angle_deg=0.,width_projection_offset_deg=0.,indoor_outdoor_diff_m=.3,comparison_scheme=None)
    p.update(supplied)
    for key,title in [('roof_structure_m','屋顶构架高度'),('aviation_limit_elev_m','航空限高高程'),('ground_elev_m','航空校核基准高程（沿用值）')]:
        p[key]=number(p[key],title,strict=False)
    p['indoor_outdoor_diff_m']=number(p['indoor_outdoor_diff_m'],'室内外高差假设',0,strict=False)
    if p['comparison_scheme'] not in (None,'A','B'):raise ValueError('对照方案须为A或B')
    aviation=p['aviation_limit_elev_m']-p['ground_elev_m']
    p['max_total_height_m']=number(p['max_total_height_m'] if p['max_total_height_m'] is not None else aviation,'含构架总高上限',maximum=aviation)
    if p['roof_structure_m']+3>p['max_total_height_m']:raise ValueError('屋顶构架高度超限，航空限高下不足一层')
    if p['district_code']!='other': raise ValueError('旧城区暂不支持目标强排')
    if p['band']!='TARGET': raise ValueError('目标混排高度档须为 TARGET')
    if p['mode']!='unitlib_target': raise ValueError('目标强排模式无效')
    if p['typology'] not in ('mixed','T3','S2'): raise ValueError('类型须为混排、T3 或 S2；十字四户默认禁用')
    if p['tower_typology']!='T3' or p['slab_typology']!='S2': raise ValueError('高层类型须为 T3，板式类型须为 S2')
    if type(p['allow_partial']) is not bool: raise ValueError('允许未核实套型须为布尔值')
    if p['relax_constraint'] not in (None,'width','spacing','height','envelope','sunlight'):raise ValueError('未知归因试算约束')
    if type(p['conservative_60m']) is not bool:raise ValueError('保守面宽开关须为布尔值')
    p['north_angle_deg']=number(p['north_angle_deg'],'推断坐标北向角',-180,strict=False,maximum=180)
    p['width_projection_offset_deg']=number(p['width_projection_offset_deg'],'面宽替代投影轴偏角',-180,strict=False,maximum=180)
    p['layout_method']='行列式：同排混型前后对齐，北高中南低三排骨架；整体平移和行间余量枚举'
    external=Path(os.environ.get('QP_CONTEXT_ROOT',Path(__file__).resolve().parents[4]/'xiancun_north'))
    p['fixed_obstacles']=p.get('fixed_obstacles',[dict(path=str(external/'geojson/substation_in_c.geojson'),unit='mm',coordinate_system='c_7m',outline='SUB_outline_exact',comparison='SUB_outline_mainwall',annex_included=True,highrise_distance_m=20.,multi_distance_m=10.)])
    p['north_status']='推断：0°为广州地方坐标北；a图坐标标注及a→c旋转约2.79e-7rad；收敛角GIS推算约0.02°，未核实'
    p['row_composition_limit']=3
    p['row_floor_schedules']={'middle':[19,16,12,9,8,6,4], 'south':[8,6,4]}
    p['row_beam_per_row_count']=True
    p['row_height_diversity_reserve']=6
    p['row_beam_width']=24
    p['row_anchor_fractions']=[0,.25,.5,.75,1]
    p['row_north_insets_m']=list(range(0,41,4))
    p['spacing_relaxation_gap_method']='消防下限起每4m枚举至原规则排距+8m，并保留原规则排距及0/4/8m余量；只对间距归因启用'
    p['comparison_row_extra_gaps_m']=list(range(9)) if p['comparison_scheme'] else [0,4,8]
    p['row_translation_method']='逐排高度带截线交集横向区间内按0/25/50/75/100%整排平移；包含复验0.01m；同排前后对齐；跨排独立横移，不强制同宽同列'
    p['redline_width_m']=number(p['redline_width_m'],'红线投影面宽')
    if type(p['seed']) is not int: raise ValueError('种子须为整数')
    if type(p['max_buildings']) is not int or not 1<=p['max_buildings']<=40: raise ValueError('最大栋数须为1至40的整数')
    config=yaml.safe_load(paths['config_path'].read_text())
    limit=max(t['target_h_m'] for t in config['project_height_targets'])
    for key,title,maximum in [('target_gfa_m2','目标计容面积',None),('height_limit_m','允许高度上限',limit),
                               ('tolerance','目标容差',.1),('core_w','交通核宽',30),('core_d','交通核深',30),('grid_step_m','网格步长',20)]:
        p[key]=number(p[key],title,maximum=maximum)
    if p['grid_step_m']<1: raise ValueError('网格步长不得小于1米')
    if p['floor_height_m']!=3: raise ValueError('目标强排层高固定为3米')
    p['max_floors']=int(min(p['height_limit_m'],p['max_total_height_m']-p['roof_structure_m'])//3)
    if p['max_floors']<1:raise ValueError('限高下不足一层')
    p['binding_height_limit']='屋面高度上限' if p['height_limit_m']<=p['max_total_height_m']-p['roof_structure_m'] else '航空含构架总高上限'
    p['band_height_limits_m']={b['id']:b['h_m'] for b in config['regulation_bands']}
    if p['relax_constraint']=='height':
        p['max_floors']=80;p['height_limit_m']=240.;p['max_total_height_m']=246.
    p['high_floor_schedule']=sorted(set([p['max_floors'],min(50,p['max_floors']),min(40,p['max_floors']),min(30,p['max_floors']),20]),reverse=True)
    if p['north_angle_deg'] and 'redline_width_m' not in supplied:
        source=read_json(paths['envelope_path'])
        boundaries=[f for f in source['features'] if f['properties'].get('layer') in ('SITE','SITE_BOUNDARY')]
        if len(boundaries)!=1:raise ValueError('红线投影面宽需要唯一SITE_BOUNDARY轮廓或显式redline_width_m')
        redline=to_north(shape(boundaries[0]['geometry']),p['north_angle_deg'])
        p['redline_width_m']=redline.bounds[2]-redline.bounds[0]
    p['width_measurement']='推断坐标北向垂直轴投影（北向0时为东西向X轴），标准层SU_FLOOR并集+核；全部≥10层累加；主红线取输入SITE，量法待主管部门确认'
    return p


def fire_height(building):
    return building['floors']*building.get('floor_height_m',3.)+building.get('indoor_outdoor_diff_m',.3)


def fire_class(building):
    h=fire_height(building)
    return '一类高层' if h>54 else '二类高层' if h>27 else '多层'


def fire_requirement(a,b):
    # 表5.2.2，假设一、二级耐火，无折减；消防高度含室内外高差假设。
    high=sum(fire_height(v)>27 for v in (a,b))
    return 13. if high==2 else 9. if high else 6.


def pair_relation(a,b):
    ga=to_north(a['geometry'],a.get('north_angle_deg',0))
    gb=to_north(b['geometry'],b.get('north_angle_deg',0))
    ax,ay,az,aw=ga.bounds;bx,by,bz,bw=gb.bounds
    ox=min(az,bz)-max(ax,bx)>1e-8;oy=min(aw,bw)-max(ay,by)>1e-8
    return ('正面',[0],ga,gb) if ox and not oy else ('山墙',[1],ga,gb) if oy and not ox else ('错位',[0,1],ga,gb)


def pair_cell(a,b):
    """返回唯一控制单元格；错位分别评估方向后仅记录控制格，不合并引用。"""
    relation,directions,ga,gb=pair_relation(a,b)
    cells=[]
    for direction in directions:
        blocker,receiver=(a,b) if (ga.centroid.y<gb.centroid.y if direction==0 else ga.centroid.x>gb.centroid.x) else (b,a)
        ca,cb=blocker['classification'],receiver['classification']
        height=blocker.get('roof_height_m',blocker['floors']*3.)
        value,cite,formula=spacing('residential',cb['row'],ca['col']+direction,height,'other')
        if value is None or '疑义' in formula:value=math.inf
        cells.append(dict(value=value,reference=cite,formula=formula,H1_roof_m=height,
                          row=cb['row'],column=chr(65+ca['col']+direction)))
    return max(cells,key=lambda cell:cell['value'])


def pair_requirement(a,b):
    cell=pair_cell(a,b)
    return max(fire_requirement(a,b),cell['value']),cell['reference'],cell['formula']


def candidates(template,envelope,step):
    x0,y0,x1,y1=envelope.bounds
    a,b,c,d=template['geometry'].bounds
    prepared=prep(envelope.buffer(.01))
    result=[]
    for y in np.arange(y0-b,y1-d+1e-8,step):
        for x in np.arange(x0-a,x1-c+1e-8,step):
            g=affinity.translate(template['geometry'],float(x),float(y))
            if prepared.contains(g): result.append((float(x),float(y),g))
    return result


def search(templates,envelopes,p):
    """整排骨架有限枚举+束搜索；同排混型前后对齐，高层从北向南递降。"""
    check=p.pop('_suncheck');incumbent=p.pop('_incumbent',[]);angle=p['north_angle_deg']
    from .obstacles import load_obstacles,obstacle_rows
    fixed=load_obstacles(p.get('fixed_obstacles',[]))
    envs={k:to_north(v,angle) for k,v in envelopes.items()}
    prepared_envs={k:prep(v.buffer(.01)) for k,v in envs.items()}
    attempts=[];beam=[];best=[];best_gfa=0.
    classification_cache={}
    def gross(items):return sum(b['template']['control_per_floor_m2']*b['floors'] for b in items)
    def item(t,f,band,x,y,row):
        key=(id(t),f)
        if key not in classification_cache:classification_cache[key]=classify(t,f*3,f,0)
        return dict(template=t,x=x,y=y,geometry=affinity.translate(t['geometry'],x,y),floors=f,band=band,
                    indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'],total_height_m=f*3+p['roof_structure_m'],classification=classification_cache[key],row_index=row)
    def valid(items,check_sun=False):
        if len(items)>p['max_buildings']:return False
        if p['relax_constraint']!='width' and not width_valid(items,p):return False
        for i,a in enumerate(items):
            if not prepared_envs[a['band']].contains(a['geometry']):return False
            world_geometry=to_world(a['geometry'],angle)
            if any(not r['passed'] for r in obstacle_rows(world_geometry,a['floors'],fixed,p['indoor_outdoor_diff_m'])):return False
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
            if p['typology']=='T3' and t['typology']!='T3':continue
            if p['typology']=='S2' and t['typology']!='S2':continue
            for row in row_options(t,f,'H100',[],0):
                if valid(row):beam.append(row)
    if not beam:raise ValueError('行列式骨架未找到满足全部启用约束的北排；未输出默认方案')
    def prune(states):
        unique={tuple((b['template']['typology'],b['template']['units'][0]['code'],b['floors'],b['x'],b['y']) for b in state):state for state in states}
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
    print('v1.5c 北排',best_gfa,'束',len(beam),flush=True)
    for rownum,(band,ceiling) in enumerate([('H60',19),('H24',8)],1):
        expanded=list(beam)
        for old in beam:
            for t in templates:
                if t['typology']=='T3' and p['typology']=='S2':continue
                for f in p['row_floor_schedules']['middle' if rownum==1 else 'south']:
                    if (p['comparison_scheme']=='A' and f==9) or f>min(ceiling,p['max_floors']) or f>min(b['floors'] for b in old):continue
                    for row in row_options(t,f,band,old,rownum):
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
        print('v1.5c',band,best_gfa,'束',len(beam),flush=True)
    if incumbent and valid(incumbent,check_sun=True) and gross(incumbent)>best_gfa:
        best=incumbent;best_gfa=gross(incumbent)
        attempts.append(dict(stage='保留全约束可行基线',max_gfa_m2=best_gfa))
    # 返回世界坐标，逐栋记录唯一北向；template坐标仍为北向局部坐标。
    result=[]
    for b in best:
        x,y=rotate_xy((b['x'],b['y']),angle)
        result.append(dict(b,x=x,y=y,geometry=to_world(b['geometry'],angle),north_angle_deg=angle))
    return result,attempts,best_gfa


def run_target(paths,params=None):
    from .service import export_dxf
    from .metrics import recompute_metrics
    from .preview import draw_plan
    started=time.perf_counter();p=validate(params,paths)
    source=read_json(paths['envelope_path']);layers={f['properties']['layer']:f for f in source['features']}
    needed=['H100','H60','H24']
    if any('ENV_'+b not in layers for b in needed) or 'SITE_BOUNDARY' not in layers: raise ValueError('目标混排需要用地界及 H24、H60、H100 三档包络')
    envs={b:shape(layers['ENV_'+b]['geometry']) for b in needed};site=shape(layers['SITE_BOUNDARY']['geometry'])
    if any(g.is_empty or not g.is_valid or not g.within(site.buffer(.01)) for g in envs.values()): raise ValueError('目标包络无效或超出用地界')
    units=load_library(paths['catalog_path'],p['unit_codes'],p['allow_partial']);p['unit_codes']=[u['code'] for u in units]
    templates=[]
    for kind in ('T3','S6','S4','S2'):
        for u in units:
            if kind=='T3' and u['code'] not in ('E1','D1') and not (p['allow_partial'] and u['geometry_status']=='partial'):continue
            templates.append(assemble(u,kind,p['core_w'],p['core_d']))
    if not templates or (p['typology']!='S2' and not any(t['typology']=='T3' for t in templates)):raise ValueError('高层三户须选择 E1 或 D1；未核实套型需显式开启')
    if p['relax_constraint']=='envelope':envs={b:site for b in envs}
    baseline=paths['project_dir']/'massing/target/massing.geojson'
    if p['relax_constraint'] and baseline.is_file():
        old=read_json(baseline)
        if old.get('properties',{}).get('layout_method')==p['layout_method'] and old.get('properties',{}).get('north_angle_deg')==p['north_angle_deg']:
            incumbent=[]
            for f in old['features']:
                prop=f['properties']
                if prop['layer']!='QP_BLDG':continue
                t=next((t for t in templates if t['typology']==prop['typology'] and t['units'][0]['code']==prop['unit_codes'][0]),None)
                if t is None:incumbent=[];break
                g=to_north(shape(f['geometry']),p['north_angle_deg'])
                incumbent.append(dict(template=t,x=g.bounds[0],y=g.bounds[1],geometry=g,floors=prop['floors'],band=prop['band'],indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'],total_height_m=prop['total_height_m'],classification=classify(t,prop['height_m'],prop['floors'],0),row_index=prop['row_index']))
            p['_incumbent']=incumbent
    p['_suncheck']=make_suncheck(source,paths,p['north_angle_deg'])
    if p['relax_constraint']=='spacing':
        # 扩充候选可能改变有限束的保留分支；两种排距枚举均跑，保留最大可行结果。
        trials=[];all_attempts=[]
        for schedule in ('fire_only','expanded'):
            trial=dict(p,spacing_gap_schedule=schedule)
            result=search(templates,envs,trial)
            trials.append(result)
            all_attempts.extend(dict(a,spacing_gap_schedule=schedule) for a in result[1])
        selected,_,max_found=max(trials,key=lambda r:r[2])
        attempts=all_attempts
        p.pop('_suncheck',None);p.pop('_incumbent',None)
        p['spacing_gap_schedules']=['fire_only','expanded']
    else:
        selected,attempts,max_found=search(templates,envs,p)
    assumptions=[f"室内外高差indoor_outdoor_diff_m={p['indoor_outdoor_diff_m']}m为保守假设；项目无室外设计地坪标高；消防H_fire=层数×3+高差；不并入附表五H1",'变电站为3F、17.8m多层丙类厂房；表3.4.1待补依据／待核原表，按CAD工具人提供20/15/10m执行',AREA_NOTE,'屋顶构架高度假设：默认6米，可调；日照保守按整栋标准层轮廓升至含构架总高；间距按第55条（十一）采用屋面/女儿墙高度，不含构架，包络档按屋面高度','交通核假设：三户齐南共用后侧T形核，板式两户单元拼接；核宽/深参数见参数表；未设计疏散、结构或真实交通连通',
      '标准层来自库内三类线毫米×0.001；库无完整标准层、核几何、层高或适用高度；层高3米为项目假设',
      'T4默认禁用；T3与S2×n所有主窗及阳台朝南，窗外移1mm不在本楼内',
      '窗位假设：取各户 SU_UNIT 南向外墙最长水平边中点；无窗洞资料',
      f"坐标北向推断：north_angle_deg={p['north_angle_deg']:g}°，从图面+Y顺时针；0°为广州地方坐标北，依据a图标注及a→c近单位旋转；收敛角GIS推算约0.02°未核实；骨架/太阳/间距共用",
      '阳台线遮挡处理：保守沿用含阳台 SU_FLOOR 整高棱柱；未细化阳台栏板/顶板，不额外叠加阳台实体',
      '全部本方案楼栋与已知高度邻栋参与日照；未知邻栋高度须明确排除或显式假设',
      '行列式骨架固定种子有限枚举：北排高层、南排逐级降低；同排可混型混高，前后对齐；整体平移与排间余量枚举；不保证全局最优',
      '最大可达值为本次确定性搜索找到的最大可行值，不是连续空间全局最优证明；不放宽包络、限高或间距',
      'skill19附表五（二）逐对按遮挡/被遮挡行列查表；疑义单元格排除，不用兜底；斜对取南/东较严值；综合规划合规待复核']
    features=[f for f in source['features'] if f['properties']['layer'] in ('SITE_BOUNDARY','NEIGHBOR_BLDG','ROAD_EDGE','ENV_H24','ENV_H60','ENV_H100')]
    for i,b in enumerate(selected,1):
        if not b['geometry'].within(envs[b['band']].buffer(.01)):raise RuntimeError('目标楼栋超出对应包络')
        new_features=features_for(b['template'],b['x'],b['y'],i,b['floors'],b['band'],b['classification'],p)
        for f in new_features:f['properties']['row_index']=b['row_index']
        features.extend(new_features)
    data=dict(type='FeatureCollection',properties=dict(mode=p['mode'],band='TARGET',unit='m',target_gfa_m2=p['target_gfa_m2'],tolerance=p['tolerance'],
              envelope_path=str(paths['envelope_path']),north_angle_deg=p['north_angle_deg'],indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'],comparison_scheme=p['comparison_scheme'],layout_method=p['layout_method'],assumptions=assumptions,area_basis=AREA_NOTE),features=features)
    metrics=recompute_metrics(data)
    reached=abs(metrics['gross_floor_area_m2']-p['target_gfa_m2'])<=p['target_gfa_m2']*p['tolerance']+1e-8
    status='completed' if reached else 'completed_below_target'
    constraint='H100包络可落位面积及附表五（二）塔间距限制；低档包络/限高及塔板混排间距限制；行列式有限骨架搜索不保证全局最优'
    metrics.update(status=status,target_gfa_m2=p['target_gfa_m2'],target_reached=reached,delta_m2=metrics['gross_floor_area_m2']-p['target_gfa_m2'],
        delta_pct=(metrics['gross_floor_area_m2']/p['target_gfa_m2']-1)*100,gap_m2=max(0,p['target_gfa_m2']-metrics['gross_floor_area_m2']),
        gap_pct=max(0,1-metrics['gross_floor_area_m2']/p['target_gfa_m2'])*100,max_reachable_found_m2=max_found,binding_constraints=constraint)
    metrics['gap_attribution']=gap_attribution(selected,templates,envs,p,paths) if not reached and p['relax_constraint'] is None else {}
    if not reached and p['relax_constraint'] is None:metrics['gap_attribution']['sunlight_increment']=increment_sunlight(data,selected,paths,p)
    metrics['facade_width']=width_report(selected,p)
    for b in metrics['buildings']:
        b.update(H_fire_m=fire_height(dict(b,indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'])),fire_class=fire_class(dict(b,indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'])))
    metrics['feature_version']='1.5c'
    metrics['trial_only']='仅归因，非方案' if p['relax_constraint'] else None
    metrics['top_elevation_m']=max(b['total_height_m'] for b in selected)+p['ground_elev_m']
    metrics['aviation_excess_m']=max(0,metrics['top_elevation_m']-p['aviation_limit_elev_m'])
    metrics['height_limits']={k:p[k] for k in ('height_limit_m','max_total_height_m','roof_structure_m','max_floors','binding_height_limit')}
    data['properties']['facade_width']=metrics['facade_width']
    data['properties']['feature_version']='1.5c'
    data['properties']['trial_only']='仅归因，非方案' if p['relax_constraint'] else None
    p.update(assumptions=assumptions,search_attempts=attempts,area_basis=AREA_NOTE,source_paths={k:str(v) for k,v in paths.items()})
    from .obstacles import load_obstacles,obstacle_rows,east_strip_report
    fixed=load_obstacles(p['fixed_obstacles'])
    metrics['fixed_obstacles']=[]
    metrics['east_strip']=east_strip_report(site,envs,fixed)
    rows=[]
    for i,a in enumerate(selected):
        for j in range(i+1,len(selected)):
            b=selected[j];required,cite,formula=pair_requirement(a,b);distance=a['geometry'].distance(b['geometry'])
            if p['relax_constraint']!='spacing' and (not math.isfinite(required) or distance+1e-8<required):raise RuntimeError('目标方案间距验收失败')
            rows.append({'楼栋对':f'B{i+1:03d} / B{j+1:03d}','规则表及行列引用':cite,'间距关系':pair_relation(a,b)[0],'遮挡屋面H1米':pair_cell(a,b)['H1_roof_m'],'表五单格值':pair_cell(a,b)['value'],'外轮廓实测米':'','主墙线实测米':'','甲消防高度米':fire_height(a),'乙消防高度米':fire_height(b),'甲消防分类':fire_class(a),'乙消防分类':fire_class(b),'消防要求值':fire_requirement(a,b),'要求间距米':required,'实测间距米':distance,'计算原式':formula,'结论':'仅归因，解除间距' if p['relax_constraint']=='spacing' else '满足本资料间距值','声明':DISCLAIMER})
    for i,a in enumerate(selected,1):
        for r in obstacle_rows(a['geometry'],a['floors'],fixed,p['indoor_outdoor_diff_m']):
            metrics['fixed_obstacles'].append(dict(bldg_id=f'B{i:03d}',**r))
            rows.append({'楼栋对':f'B{i:03d} / '+r['id'],'规则表及行列引用':'技规第五十五条；GB50016表3.4.1待核原表／待补依据','间距关系':'固定障碍物','遮挡屋面H1米':'','表五单格值':'','甲消防高度米':fire_height(a),'甲消防分类':fire_class(a),'技规退电站要求米':r['planning_required_m'],'技规实测米':r['exact_m'],'消防实测米':r['exact_m'],'消防要求值':r['fire_required_m'],'要求间距米':r['required_m'],'实测间距米':r['exact_m'],'外轮廓实测米':r['exact_m'],'主墙线实测米':r['mainwall_m'],'计算原式':'max(并集外缘技规退让,表3.4.1消防待核原表)','结论':'满足' if r['passed'] else '不满足','声明':DISCLAIMER})
    out=paths['massing_dir'];out.mkdir(parents=True,exist_ok=True)
    write_json(out/'massing.geojson',data);write_json(out/'params.json',p);write_json(out/'metrics.json',metrics)
    export_dxf(data,out/'massing.dxf');draw_plan(data,out/'massing.svg')
    fields=['楼栋','类型','所在档','层数','屋面高度米','含构架总高米','消防高度米','消防分类','限高控制','是否达限高','户数','控制口径计容平方米','几何口径计容平方米']
    write_csv(out/'metrics.csv',fields,[dict(zip(fields,[b['bldg_id'],b['typology'],b['band'],b['floors'],b['height_m'],b['total_height_m'],b['H_fire_m'],b['fire_class'],b['binding_height_limit'],b['height_limited'],b['units'],b['gross_floor_area_m2'],b['geometric_gfa_m2']])) for b in metrics['buildings']]+[dict(zip(fields,['合计','','','','','','','',metrics['total_units'],metrics['gross_floor_area_m2'],metrics['geometric_gfa_m2']]))])
    write_csv(out/'spacing_check.csv',['楼栋对','规则表及行列引用','间距关系','遮挡屋面H1米','表五单格值','外轮廓实测米','主墙线实测米','甲消防高度米','乙消防高度米','甲消防分类','乙消防分类','技规退电站要求米','技规实测米','消防实测米','消防要求值','要求间距米','实测间距米','计算原式','结论','声明'],rows)
    report=['# 标准户型库目标混排报告' if not p['relax_constraint'] else '# 仅归因，非方案：单独解除'+p['relax_constraint'],DISCLAIMER,
        f"最高顶部高程{metrics['top_elevation_m']:.3f}m；航空限高{p['aviation_limit_elev_m']:.3f}m；超出{metrics['aviation_excess_m']:.3f}m。", 
        f"目标计容 {p['target_gfa_m2']:.2f}㎡，容差±{p['tolerance']:.2%}。" ,
        f"{'达到' if reached else '未达到'}目标带；控制计容 {metrics['gross_floor_area_m2']:.2f}㎡；几何对照 {metrics['geometric_gfa_m2']:.2f}㎡；偏差 {metrics['delta_m2']:.2f}㎡ / {metrics['delta_pct']:.2f}%；缺口 {metrics['gap_m2']:.2f}㎡。",
        '缺口归因数字：'+__import__('json').dumps(metrics['gap_attribution'],ensure_ascii=False),
        f"容积率 {metrics['far']:.4f}，密度 {metrics['coverage']:.2%}；搜索最大找到 {max_found:.2f}㎡。约束：{constraint}"]
    report += ['面宽校核：'+__import__('json').dumps(metrics['facade_width'],ensure_ascii=False),p['width_measurement'],'主窗规则：所有主窗朝南；窗点不在本楼内部，外移1mm；首层0.9m日照筛选，固定棱柱下上层可见分钟单调不减。']
    report += [f"- {b['bldg_id']}：{b['typology']}，{b['band']}，{b['floors']}层 / {b['height_m']}米屋面 / {b['total_height_m']}米含构架，限高控制{b['binding_height_limit']}，{b['units']}户，计容{b['gross_floor_area_m2']:.2f}㎡" for b in metrics['buildings']]
    report += [f'间距校核{len(rows)}对，均有行列引用且满足本资料间距值；全部楼栋在对应包络0.01米容差内。','## 假设清单']+['- '+a for a in assumptions]
    (out/'report.md').write_text('\n\n'.join(report)+'\n')
    return dict(status=status,band='TARGET',output_dir=str(out),metrics=metrics,params=p,warnings=assumptions,
                elapsed_seconds=time.perf_counter()-started,disclaimer=DISCLAIMER,artifacts={f.name:str(f.resolve()) for f in out.iterdir() if f.is_file()})


def gap_attribution(selected, templates, envelopes, p, paths):
    """数字证据仅供解释；增量试算不回流搜索或默认成果。"""
    import copy
    from shapely.ops import unary_union
    evidence={}
    for band,env in envelopes.items():
        occupied=unary_union([b['geometry'] for b in selected])
        evidence[band]=dict(envelope_area_m2=env.area,remaining_area_m2=env.difference(occupied).area)
    deficits=[]
    for t in templates:
        band='H100' if t['typology']=='T3' else 'H60'
        floors=p['max_floors'] if band=='H100' else min(19,p['max_floors'])
        best=None
        for x,y,g in candidates(t,envelopes[band],p['grid_step_m']):
            item=dict(geometry=g,floors=floors,indoor_outdoor_diff_m=p['indoor_outdoor_diff_m'],total_height_m=floors*3+p['roof_structure_m'],classification=classify(t,floors*3,floors,0))
            conflicts=[]
            for i,b in enumerate(selected,1):
                required,cite,formula=pair_requirement(item,b);actual=g.distance(b['geometry'])
                if actual<required:
                    conflicts.append(dict(building=f'B{i:03d}',required_m=required if math.isfinite(required) else None,actual_m=actual,shortfall_m=required-actual if math.isfinite(required) else None,reference=cite,formula=formula))
            score=max((v['shortfall_m'] if v['shortfall_m'] is not None else 1e9 for v in conflicts),default=0)
            if best is None or score<best[0]:best=(score,conflicts)
        deficits.append(dict(typology=t['typology'],unit_code=t['units'][0]['code'],band=band,required_footprint_m2=t['geometry'].area,grid_candidate_available=best is not None,best_addition_conflicts=best[1] if best else []))
    height=dict(max_floors=p['max_floors'],controlling_limit=p['binding_height_limit'],roof_limit_m=p['height_limit_m'],total_limit_m=p['max_total_height_m'],next_roof_m=(p['max_floors']+1)*3,next_total_m=(p['max_floors']+1)*3+p['roof_structure_m'],roof_excess_m=max(0,(p['max_floors']+1)*3-p['height_limit_m']),total_excess_m=max(0,(p['max_floors']+1)*3+p['roof_structure_m']-p['max_total_height_m']))
    return dict(categories=['包络','间距','限高'],envelopes=evidence,additional_building_trials=deficits,height=height,scope='网格搜索最大找到值；剩余面积不是可落位证明；不宣称全局最大；日照增量试算见 sunlight_increment')


def increment_sunlight(data, selected, paths, p):
    """最小单栋整层增量，仅用于缺口归因，绝不作为输出默认方案。"""
    import copy
    from qiangpai.sunlight.service import run_sunlight
    if not selected:return {'status':'无楼栋可试算'}
    index=min(range(len(selected)),key=lambda i:selected[i]['template']['control_per_floor_m2'])
    identifier=f'B{index+1:03d}'
    trial=copy.deepcopy(data)
    for f in trial['features']:
        prop=f['properties']
        if prop.get('bldg_id')==identifier and 'floors' in prop:prop['floors']+=1
        if prop.get('bldg_id')==identifier and prop['layer']=='QP_BLDG':
            prop['height_m']+=3;prop['roof_height_m']+=3;prop['total_height_m']+=3
            prop['control_gfa_m2']+=sum(prop['area_midpoints_m2'])
    out=paths['massing_dir']/'gap_trial';out.mkdir(parents=True,exist_ok=True)
    trial['properties']['trial_only']='仅归因试算，超出默认方案；不得发布为默认方案'
    write_json(out/'massing.geojson',trial)
    r=run_sunlight(dict(geojson_path=out/'massing.geojson',sunlight_dir=out/'sunlight'),dict(all_floors=True,edge_controls_path=str(paths['edge_controls_path'])))
    m=r['metrics']
    return dict(building=identifier,increment_floors=1,increment_gfa_m2=selected[index]['template']['control_per_floor_m2'],failed_units=m['failed_units'],sampled_units=m['sampled_units'],failed_buildings=m['failed_buildings'],all_floors=True,scope='单栋增加一层的最小整数增量；未放宽默认方案规则；日照失败仅为试算事实，不证明日照为容量缺口原因')


def width_report(selected,p):
    rows=[]
    for i,b in enumerate(selected,1):
        g=to_north(b['geometry'],b.get('north_angle_deg',0))
        g=affinity.rotate(g,-p['width_projection_offset_deg'],origin=(0,0))
        width=g.bounds[2]-g.bounds[0]
        tower=b['classification']['physical_form']=='tower';high=b['floors']>=10
        limit=60 if high and p['conservative_60m'] else 80
        rows.append(dict(bldg_id=f'B{i:03d}',floors=b['floors'],physical_form='塔式' if tower else '板式',axis=f"推断坐标北向横轴+{p['width_projection_offset_deg']:g}°（北向角{p['north_angle_deg']:g}°）",width_m=width,counted=high,limit_m=limit,passed=limit is None or width<=limit+1e-8))
    total=sum(b['width_m'] for b in rows if b['counted']);limit=p['redline_width_m']*2/3
    return dict(buildings=rows,redline_width_m=p['redline_width_m'],limit_m=limit,sum_m=total,remaining_m=limit-total,
                tower_only_sum_m=sum(b['width_m'] for b in rows if b['counted'] and b['physical_form']=='塔式'),
                passed=total<=limit+1e-8 and all(b['passed'] for b in rows),measurement=p['width_measurement'],conservative_60m=p['conservative_60m'])


def width_valid(selected,p):
    return width_report(selected,p)['passed']


def make_suncheck(source,paths,north_angle_deg=0):
    """首层0.9m为所有重复层最不利窗高；固定棱柱下可见时间随高度单调不减。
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
                xy=(pos.x+tx,pos.y+ty);point=(*xy,.9)
                if xy not in neighbor_cache:neighbor_cache[xy]=visible_minutes(point,rotate_xy((0,-1),north_angle_deg),vectors,neighbors)
                mask=neighbor_cache[xy].copy()
                if qualifying_intervals(mask)[0]<180:return False
                for key,o in obstacles:
                    cachekey=(xy,key)
                    if cachekey not in pair_cache:pair_cache[cachekey]=visible_minutes(point,rotate_xy((0,-1),north_angle_deg),vectors,[o])
                    mask &= pair_cache[cachekey]
                    if qualifying_intervals(mask)[0]<180:return False
        return True
    return check
