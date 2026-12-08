from __future__ import annotations

import csv
import math
import platform
import time
from datetime import date
from pathlib import Path
import numpy as np
import shapely
from shapely.geometry import shape
from qiangpai.layout.common import (REPO, DISCLAIMER, read_json, write_json,
                                     write_csv, number, feature)
from qiangpai.layout.preview import draw_plan
from .solar import (SOURCE, solar_terms, sun_vectors, true_to_beijing_minutes)
from .raycast import compile_obstacle, visible_minutes, qualifying_intervals


def validate_params(params):
    if params is not None and not isinstance(params, dict):
        raise ValueError('日照参数须为字典')
    p = dict(longitude=113.33, latitude=23.13, date='2001-01-20', start_time='08:00',
             end_time='16:00', step_minutes=1., minimum_continuous_minutes=5.,
             required_minutes=180., sill_height_m=.9, all_floors=False,
             bottom_floors=3, every_n_floors=5, ray_epsilon_m=.001,
             missing_neighbor_policy='exclude', assumed_neighbor_height_m=None,
             edge_controls_path=None)
    unknown = set(params or {})-set(p)
    if unknown:
        raise ValueError('未知日照参数：{}'.format(', '.join(sorted(unknown))))
    p.update(params or {})
    p['longitude'] = number(p['longitude'], '经度', -180, strict=False, maximum=180)
    p['latitude'] = number(p['latitude'], '纬度', -89.9, strict=False, maximum=89.9)
    try:
        date.fromisoformat(p['date'])
    except (TypeError, ValueError):
        raise ValueError('日照日期须为有效 YYYY-MM-DD')
    for key in ('start_time', 'end_time'):
        try:
            parts = p[key].split(':')
            if len(parts) != 2:
                raise ValueError()
            hour, minute = [int(v) for v in parts]
            if not (0 <= hour <= 24 and 0 <= minute < 60 and (hour < 24 or minute == 0)):
                raise ValueError()
        except (AttributeError, TypeError, ValueError):
            raise ValueError('{} 须为有效 HH:MM'.format(key))
        p[key+'_minutes'] = hour*60+minute
    if p['end_time_minutes'] <= p['start_time_minutes']:
        raise ValueError('日照结束时间须晚于开始时间（单日有效带）')
    for key in ('step_minutes', 'minimum_continuous_minutes', 'required_minutes', 'ray_epsilon_m'):
        p[key] = number(p[key], key, maximum=1 if key == 'step_minutes' else None)
    p['sill_height_m'] = number(p['sill_height_m'], '窗台高度', strict=False)
    for key in ('bottom_floors', 'every_n_floors'):
        if type(p[key]) is not int or p[key] < 1:
            raise ValueError('{} 须为正整数'.format(key))
    if not isinstance(p['all_floors'], bool):
        raise ValueError('all_floors 须为布尔值')
    if p['missing_neighbor_policy'] not in ('exclude', 'assume'):
        raise ValueError('缺失邻栋高度策略须为 exclude 或 assume')
    if p['missing_neighbor_policy'] == 'assume':
        p['assumed_neighbor_height_m'] = number(p['assumed_neighbor_height_m'], '假设邻栋高度')
    duration = (p['end_time_minutes']-p['start_time_minutes'])/p['step_minutes']
    if abs(duration-round(duration)) > 1e-8:
        raise ValueError('有效时段须能被时间步长整除')
    p['time_bin_count'] = int(round(duration))
    p['disclaimer'] = DISCLAIMER
    return p


def sampled_floors(count, params):
    if params['all_floors']:
        return list(range(1, count+1))
    return sorted(set(range(1, min(count, params['bottom_floors'])+1)) |
                  set(range(params['every_n_floors'], count+1, params['every_n_floors'])))


def clock_text(minutes):
    total_seconds = int(round(float(minutes)*60))
    hour, second = divmod(total_seconds, 3600)
    minute, second = divmod(second, 60)
    return '{:02d}:{:02d}'.format(hour, minute) if second == 0 else '{:02d}:{:02d}:{:02d}'.format(hour, minute, second)


def interval_text(intervals):
    return '；'.join('{}–{}'.format(clock_text(a), clock_text(b)) for a, b in intervals)


def neighbor_obstacles(data, params):
    source = data.get('properties', {}).get('envelope_path')
    csv_path = params.get('edge_controls_path') or (str(Path(source).parent/'edge_controls.csv') if source else None)
    height_map = {}
    if csv_path and Path(csv_path).exists():
        with Path(csv_path).open(encoding='utf-8-sig', newline='') as stream:
            for row in csv.DictReader(stream):
                if row.get('neighbor_id') and row.get('neighbor_H_m'):
                    try:
                        h = float(row['neighbor_H_m'])
                    except ValueError:
                        continue
                    if math.isfinite(h) and h > 0:
                        height_map.setdefault(row['neighbor_id'], set()).add(h)
    obstacles, records, excluded = [], [], []
    for f in data['features']:
        prop = f['properties']
        if prop['layer'] != 'NEIGHBOR_BLDG':
            continue
        identifier = prop.get('neighbor_id')
        if not identifier:
            raise ValueError('邻栋缺少 neighbor_id，无法追溯')
        height = prop.get('height_m')
        source_label = 'v3 GeoJSON height_m；'+str(prop.get('height_status', '高度状态未提供'))
        if height is None and identifier in height_map:
            height = max(height_map[identifier])
            source_label = 'edge_controls.csv 按 neighbor_id 匹配；多值取较高（保守假设）' if len(height_map[identifier]) > 1 else 'edge_controls.csv 按 neighbor_id 匹配'
        if height is None:
            if params['missing_neighbor_policy'] == 'assume':
                height = params['assumed_neighbor_height_m']
                source_label = '高度缺失，使用显式 assumed_neighbor_height_m 假设'
            else:
                excluded.append(dict(neighbor_id=identifier, reason='周边未纳入：高度缺失，未静默补数'))
                continue
        height = number(height, '邻栋 {} 高度'.format(identifier))
        geom = shape(f['geometry'])
        if not geom.is_valid or geom.is_empty:
            raise ValueError('邻栋 {} 几何无效'.format(identifier))
        obstacles.append(compile_obstacle(geom, height, identifier))
        records.append(dict(neighbor_id=identifier, height_m=height, source=source_label))
    return obstacles, records, excluded, csv_path


def analysis_points(data, params):
    buildings = [f for f in data['features'] if f['properties']['layer'] == 'QP_BLDG']
    if not buildings:
        raise ValueError('强排 GeoJSON 无 QP_BLDG 楼栋')
    points, obstacles, floors_by_building = [], [], {}
    ids = [f['properties'].get('bldg_id') for f in buildings]
    if None in ids or len(ids) != len(set(ids)):
        raise ValueError('楼栋 bldg_id 缺失或重复')
    for b in buildings:
        prop = b['properties']
        identifier = prop['bldg_id']
        for key in ('floors', 'units_per_floor'):
            if type(prop.get(key)) is not int or prop[key] < 1:
                raise ValueError('楼栋 {} 的 {} 须为正整数'.format(identifier, key))
        floor_height = number(prop.get('floor_height_m'), '楼栋层高')
        height = number(prop.get('height_m'), '楼栋高度')
        if floor_height*prop['floors'] > height+1e-8 or params['sill_height_m'] >= floor_height:
            raise ValueError('楼栋 {} 高度/层数/窗台不一致'.format(identifier))
        geom = shape(b['geometry'])
        if geom.is_empty or not geom.is_valid:
            raise ValueError('楼栋 {} 几何无效'.format(identifier))
        obstacles.append(compile_obstacle(geom, number(prop.get('total_height_m',height),'含构架遮挡高度'), identifier))
        units = [f['properties'] for f in data['features']
                 if f['properties']['layer'] == 'QP_UNIT' and f['properties']['bldg_id'] == identifier]
        if len(units) != prop['units_per_floor']:
            raise ValueError('楼栋 {} 缺少逐户 QP_UNIT，不能静默生成户位'.format(identifier))
        unit_ids = [u.get('unit_id') for u in units]
        if None in unit_ids or len(set(unit_ids)) != len(unit_ids):
            raise ValueError('楼栋 {} 户编号缺失或重复'.format(identifier))
        floors = [v for v in sampled_floors(prop['floors'], params) if v in prop.get('residential_floor_numbers', range(1, prop['floors']+1))]
        floors_by_building[identifier] = floors
        for floor in floors:
            for unit in units:
                xy = unit.get('window_xy')
                normal = unit.get('window_normal')
                if not isinstance(xy, (list, tuple)) or len(xy) != 2 or not isinstance(normal, (list, tuple)) or len(normal) != 2:
                    raise ValueError('楼栋 {} 户 {} 缺少有效窗位/外法线'.format(identifier, unit['unit_id']))
                if not all(isinstance(v, (int, float)) and math.isfinite(v) for v in list(xy)+list(normal)):
                    raise ValueError('窗位/法线须为有限数值')
                if math.hypot(*normal) < 1e-12:
                    raise ValueError('窗外法线不能为零')
                points.append(dict(bldg_id=identifier, floor=floor, unit_id=unit['unit_id'],
                                   point_id='{}-F{:02d}-{}-W1-P1'.format(identifier, floor, unit['unit_id']),
                                   unit_code=unit.get('unit_code', '未提供'), x=xy[0], y=xy[1],
                                   z=(floor-1)*floor_height+params['sill_height_m'], normal_xy=normal,
                                   window_assumption=unit.get('window_assumption', '窗位来源未注明，需复核')))
    return points, obstacles, floors_by_building, buildings


def run_sunlight(massing_dir_or_geojson, params=None, out_dir=None):
    """输入路径或 {geojson_path, sunlight_dir}；常规 out_dir 下写 sunlight/。"""
    started = time.perf_counter()
    p = validate_params(params)
    paths = dict(massing_dir_or_geojson) if isinstance(massing_dir_or_geojson, dict) else {'geojson_path': massing_dir_or_geojson}
    massing_path = Path(paths['geojson_path']).resolve()
    if massing_path.is_dir():
        massing_path = massing_path/'massing.geojson' if (massing_path/'massing.geojson').exists() else massing_path/'massing/massing.geojson'
    data = read_json(massing_path)
    p['north_angle_deg']=data.get('properties',{}).get('north_angle_deg',0)
    points, obstacles, floors_by_building, buildings = analysis_points(data, p)
    neighbours, neighbor_records, excluded, csv_path = neighbor_obstacles(data, p)
    obstacles.extend(neighbours)
    times = p['start_time_minutes']+(np.arange(p['time_bin_count'])+.5)*p['step_minutes']
    vectors = sun_vectors(p['date'], p['latitude'], times,p['north_angle_deg'])
    point_rows, fail_rows = [], []
    failed_buildings = set()
    for point in points:
        mask = visible_minutes((point['x'], point['y'], point['z']), point['normal_xy'], vectors, obstacles, p['ray_epsilon_m'])
        minutes, intervals = qualifying_intervals(mask, p['start_time_minutes'], p['step_minutes'], p['minimum_continuous_minutes'])
        passed = minutes >= p['required_minutes']-1e-9
        bj_intervals = [(float(true_to_beijing_minutes(a, p['longitude'], p['date'])),
                         float(true_to_beijing_minutes(b, p['longitude'], p['date']))) for a, b in intervals]
        point.update(minutes=minutes, passed=passed, intervals=intervals)
        row = {'楼栋': point['bldg_id'], '楼层': point['floor'], '户编号': point['unit_id'], '户型': point['unit_code'],
               '测点': point['point_id'], '窗位X米': point['x'], '窗位Y米': point['y'], '窗台Z米': point['z'],
               '受照区间真太阳时': interval_text(intervals), '受照区间北京时间': interval_text(bj_intervals),
               '累计有效分钟': minutes, '未筛短段受照分钟': float(np.count_nonzero(mask)*p['step_minutes']),
               '阈值分钟': p['required_minutes'], '示意达标': '是' if passed else '否',
               '窗位假设': point['window_assumption'], '声明': DISCLAIMER}
        point_rows.append(row)
        if not passed:
            failed_buildings.add(point['bldg_id'])
            fail_rows.append({'楼栋': point['bldg_id'], '楼层': point['floor'], '户编号': point['unit_id'],
                              '测点': point['point_id'], '累计有效分钟': minutes, '阈值分钟': p['required_minutes'],
                              '差额分钟': p['required_minutes']-minutes, '结论': '该抽样户假设窗不达标（示意）', '声明': DISCLAIMER})
    total_units = sum(b['properties'].get('residential_floors', b['properties']['floors'])*b['properties']['units_per_floor'] for b in buildings)
    assumptions = list(data.get('properties', {}).get('assumptions', [])) + [
        '经纬度113.33E/23.13N为GIS冼村北代表点，待配准确认；实际采用值见参数',
        '与skill默认113°14′/23°08′比较：项目默认经差5.8′，纬差0.2′，均<15′',
        '窗位假设：每户一个按QP_UNIT法向的主窗中心（南/东/西）；无真实窗宽/房间资料，仅为户窗示意，非满窗或正式每套合规证明',
        '抽样底部3层+每5层（可配置）；未采样层不判定，不外推全楼通过；all_floors 可全层计算',
        f"坐标北向推断：north_angle_deg={p['north_angle_deg']:g}°，只读取强排成果中的统一参数；0°为广州地方坐标北，a图标注及a→c近单位旋转；收敛角约0.02°未核实",
        'NOAA近似按当日正午固定赤纬及EoT；太阳圆心几何高度，无大气折射，未作审定软件精度标定',
        '有效带半开时间片按中点取样（默认480片），长度≥5分钟段之和；不使用±3分钟宽限',
        '本楼自身、同方案全部楼栋、已知高度邻栋参与棱柱遮挡；窗沿外法线移1mm，背面入射不计',
        '周边仅作遮挡体：条件分区高度沿用v3解释，未重新核实；未知高度按显式策略排除或假设',
        '周边现状/已批在建待建完整性、地形、高差、女儿墙、阳台檐口及屋顶构件资料缺项，棱柱模型未细化',
        '本模块计算方案户；北侧场外建前建后补算见独立offsite_north目录；未评估学校/托幼/医院/绿地对象；无正式审批结论']
    actual_lon_delta = abs(p['longitude']-(113+14/60))*60
    actual_lat_delta = abs(p['latitude']-(23+8/60))*60
    p.update(source_massing_geojson=str(massing_path), source_edge_controls_csv=csv_path,
             assumptions=assumptions, equation_of_time_minutes=solar_terms(p['date'])[1],
             declination_degrees=solar_terms(p['date'])[0], solar_formula_source=SOURCE,
             longitude_difference_arcmin=actual_lon_delta, latitude_difference_arcmin=actual_lat_delta,
             coordinate_confirmation_required=True)
    summary = dict(status='completed', disclaimer=DISCLAIMER, sampled_units=len(points), total_units=total_units,
                   untested_units=total_units-len(points), failed_units=len(fail_rows),
                   failed_sampled_units=len(fail_rows), failure_ratio=len(fail_rows)/len(points),
                   ratio_denominator='抽样户数；每户一主窗中心点，未采样层未判定',
                   failed_building_count=len(failed_buildings), failed_buildings=sorted(failed_buildings),
                   sampled_floors=floors_by_building, all_floors=p['all_floors'],
                   neighbor_count=len(neighbours), neighbor_heights=neighbor_records,
                   excluded_neighbors=excluded, params=p,
                   software=dict(python=platform.python_version(), numpy=np.__version__, shapely=shapely.__version__),
                   compliance_scope='假设窗示意，不是房间/满窗/周边影响的正式合规结论')
    base = Path(out_dir).resolve() if out_dir is not None else massing_path.parent.parent
    out = Path(paths.get('sunlight_dir', base/'sunlight')).resolve()
    out.mkdir(parents=True, exist_ok=True)
    point_fields = ['楼栋', '楼层', '户编号', '户型', '测点', '窗位X米', '窗位Y米', '窗台Z米',
                    '受照区间真太阳时', '受照区间北京时间', '累计有效分钟', '未筛短段受照分钟', '阈值分钟', '示意达标', '窗位假设', '声明']
    write_csv(out/'points.csv', point_fields, point_rows)
    write_csv(out/'fail_units.csv', ['楼栋', '楼层', '户编号', '测点', '累计有效分钟', '阈值分钟', '差额分钟', '结论', '声明'], fail_rows)
    write_json(out/'params.json', p)
    image = draw_plan(data, out/'sunlight.svg', failed_buildings, points, out/'sunlight.png')
    summary['elapsed_seconds'] = time.perf_counter()-started
    summary['preview_path'] = image
    write_json(out/'summary.json', summary)
    report = [
        '# 日照示意计算报告（七要素）', '', DISCLAIMER,
        '方案示意，非审定日照报告；未经住建部审定软件标定，不得作为报批结论。',
        '## 一、名称与委托信息',
        '项目：AT110310（输入文件所代表地块）；事项：强排方案住宅假设窗日照快筛。委托单位、正式资质和签章缺项，交付用于方案研发。',
        '## 二、资料与概况',
        '强排数据：`{}`；包络来源：`{}`。c_7m坐标，单位米；户型原mm由强排阶段×0.001。district_code=other，普通住宅示意。'.format(massing_path, data.get('properties', {}).get('envelope_path', '输入未标明')),
        '邻栋高度台账见 summary.json：纳入{}个；排除{}个；条件分区高度未测绘核实。现状/在建/待建清单完整性待确认。'.format(len(neighbours), len(excluded)),
        '## 三、法规依据',
        '日照分析 skill及日照要点摘录：国标包 GB55038、GB50180-2018、GB/T50947-2014；地方广州实施办法为送审稿、日照管理办法为征求意见稿。仅按所给示例包住宅大寒日3h，非现行法规核验。间距引用2019附表五（二），不以间距满足代替日照结论。',
        '## 四、软件名及版本',
        'qiangpai.sunlight 自研棱柱射线示意核心；Python {} / NumPy {} / Shapely {}；未标定，非审定软件。'.format(platform.python_version(), np.__version__, shapely.__version__),
        '太阳位置采用[NOAA公式]({})，当日正午固定赤纬/EoT；几何圆心，不加折射。'.format(SOURCE),
        '## 五、各项参数',
        '日期{}（2001年大寒基准默认01-20）；经度{}E，纬度{}N，GIS代表点待配准。相对skill默认经差{:.3f}′/纬差{:.3f}′，{}。'.format(p['date'], p['longitude'], p['latitude'], actual_lon_delta, actual_lat_delta, '均<15′' if max(actual_lon_delta, actual_lat_delta)<15 else '超过15′，应另核代表坐标'),
        '真太阳时 {}–{}，步长{}min，{}片，中点采样；连续≥{}min计入；阈值{}min；窗台=层地坪+{}m。'.format(p['start_time'], p['end_time'], p['step_minutes'], p['time_bin_count'], p['minimum_continuous_minutes'], p['required_minutes'], p['sill_height_m']),
        '地方平太阳时=北京时间+4(λ−120)；真太阳时=地方平太阳时+EoT；故北京时间=真太阳时+4(120−λ)−EoT。EoT={:.5f}min；赤纬={:.5f}°。太阳时不取模，跨日保留偏移。'.format(p['equation_of_time_minutes'], p['declination_degrees']),
        '每户假设一个主窗中心（窗宽/满窗范围未知）；抽样楼层{}。全部参数及假设见 params.json。'.format(floors_by_building),
        '## 六、计算范围',
        '{}栋本方案楼栋（含本楼自身遮挡）+{}个周边棱柱。几何保留凹边和洞，射线逐分钟向太阳；外法线偏移{}m避免外墙自遮误判；内部窗仍被本楼遮挡。'.format(len(buildings), len(neighbours), p['ray_epsilon_m']),
        '周边排除清单：{}。未提供屋顶附属物/地形；未计算邻栋窗及建设前后变化；未读取不存在的 TG_SUNBUILD/TG_SUNTESTED 大文件。'.format(excluded or '无已知高度缺失的邻栋被排除（不代表周边资料完整）'),
        '## 七、结论（图、表、文）',
        '总户数{}；测试{}户；未测{}户；抽样假设窗不达标{}户，比例{:.2%}（分母=测试户数）；涉及{}栋。不得外推未采样层通过。耗时{:.2f}s。'.format(total_units, len(points), total_units-len(points), len(fail_rows), summary['failure_ratio'], len(failed_buildings), summary['elapsed_seconds']),
        'points.csv 保留户/楼层/点映射、真太阳时和北京时间区间；fail_units.csv 逐户列差额；summary.json 保存邻栋高度来源；sunlight.svg/PNG 红色表示存在抽样不达标户。',
        'PNG状态：'+('已输出（PIL）' if Path(image).suffix=='.png' else 'PIL不可用，仅输出SVG回退'),
        '## 假设清单与待核项'] + ['- '+s for s in assumptions]
    (out/'report.md').write_text('\n\n'.join(report)+'\n', encoding='utf-8')
    return dict(status='completed', output_dir=str(out), metrics=summary,
                artifacts={f.name: str(f.resolve()) for f in out.iterdir() if f.is_file()},
                disclaimer=DISCLAIMER)
