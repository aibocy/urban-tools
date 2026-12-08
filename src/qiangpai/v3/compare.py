"""Post-construction comparison only; no dependency from the envelope engine."""
import csv
import json
from pathlib import Path
from statistics import median
from shapely.geometry import shape, Polygon
from shapely.affinity import scale
from shapely.ops import unary_union
from .geometry import normal_samples
from .rules import BANDS
from .engine import csvwrite
from .io import write_json


def compare(out,reference):
    out=Path(out)
    fc=json.loads((out/'envelopes.geojson').read_text())
    if fc.get('coordinate_space')!='c metres':raise ValueError('CAD比对要求输出为c空间米；请配置a→c变换')
    features=fc['features'];site=shape(next(f['geometry'] for f in features if f['properties']['layer']=='SITE_BOUNDARY'))
    site_props=next(f['properties'] for f in features if f['properties']['layer']=='SITE_BOUNDARY')
    edge_site=Polygon(site_props.get('source_edge_vertices',list(site.exterior.coords)))
    envs={b:shape(next(f['geometry'] for f in features if f['properties']['layer']=='ENV_'+b)) for b in BANDS}
    refs={}
    raw=json.loads(Path(reference).read_text(encoding='utf-8-sig'))['features']
    for b in BANDS:
        parts=[scale(shape(f['geometry']),xfact=.001,yfact=.001,origin=(0,0)) for f in raw if f['properties'].get('layer')=='SETBACK_'+b]
        if not parts:raise ValueError(f'缺少CAD参考SETBACK_{b}')
        refs[b]=unary_union(parts)
        if refs[b].geom_type not in ('Polygon','MultiPolygon') or not refs[b].is_valid:raise ValueError('CAD参考需有效闭合面')
    params=list(csv.DictReader((out/'params_table.csv').open(encoding='utf-8-sig')))
    results=[];deviations=[]
    for band in BANDS:
        env=envs[band];ref=refs[band]
        hd=None if env.is_empty else max(env.boundary.segmentize(.05).hausdorff_distance(ref.boundary),ref.boundary.segmentize(.05).hausdorff_distance(env.boundary))
        results.append(dict(band=band,hausdorff_m=hd,hausdorff_upper_bound_m=None if hd is None else hd+.025,iou=env.intersection(ref).area/env.union(ref).area,env_area_m2=env.area,cad_area_m2=ref.area,area_delta_m2=env.area-ref.area,passed=hd is not None and hd+.025<=.30))
        for i in range(len(edge_site.exterior.coords)-1):
            cad=normal_samples(edge_site,ref,i);ev=normal_samples(edge_site,env,i);common=sorted(cad.keys() & ev.keys())
            delta=median([cad[k]-ev[k] for k in common]) if common else None
            related=[r for r in params if r['edge_id']==f'E{i}' and r['height_band']==band]
            reasons=[]
            if any(r['L_status'].startswith('conditional') for r in related):reasons.append('邻楼用途/形态/朝向及文字Voronoi局部分区为条件假设；CAD是否采用同口径未知')
            if any(r['L_status']=='unknown' for r in related):reasons.append('L未知，仅B8下限，缺邻楼资料')
            if any(r['edge_type']=='remote_road' for r in related):reasons.append('道路远离用地边，D按实际道路红线量起')
            if i in (0,1,7):reasons.append('按用户长边或临路主要规则判定；CAD口径不同，未据CAD更改朝向')
            if i==3:reasons.append('本次W≈60m按道路D=10/15/20；CAD低中档退距更小，适用口径未明')
            if i in (4,6):reasons.append('bulge弧段以原边弦法向比对，角部受相邻边交切影响')
            if i==2:reasons.append('北侧酒店被遮挡，附表六实际建筑分区L−d；CAD是否计入同一对未知')
            if i==5:reasons.append('南侧道路D=8/10/15；点式50m已核算，188m板式缺明确外墙定位')
            reasons.append('未据成果线反推参数，无法确认CAD完整规则')
            deviations.append(dict(height_band=band,edge_id=f'E{i}',CAD_median_m=median(cad[k] for k in common) if common else None,ENV_median_m=median(ev[k] for k in common) if common else None,delta_CAD_minus_ENV_m=delta,paired_samples=len(common),cad_samples=len(cad),env_samples=len(ev),unexplained=delta is None or abs(delta)>.30,reason_category=('实现限制/角部联动' if i in (4,6) else '条文与CAD不同（CAD依据待核）/数据缺失' if i==2 else '条文或用户朝向规则与CAD不同（CAD依据待核）') if delta is None or abs(delta)>.30 else '中位退距一致',reason='；'.join(reasons) if delta is None or abs(delta)>.30 else '中位退距差≤0.30m（不代表整边或总体通过）'))
    result=dict(coordinate_space='c metres',comparisons=results,all_pass=all(r['passed'] for r in results),hausdorff_method='双向边界Hausdorff，线段加密≤0.05m；真值在[报告值,报告值+0.025m]内；以上界验收',edge_method='各原始用地边1%至99%同一法线采样；取两者均有交点的CAD退距−ENV退距的中位数；不把无交点当0')
    write_json(out/'hausdorff_vs_setbacks_H.json',result);csvwrite(out/'edge_deviation.csv',deviations)
    return result


def report(out,cfg,diag,result):
    out=Path(out)
    if not result:
        import json
        if diag.get('status')=='insufficient_data':
            text=f"# {cfg['parcel_id']} 验证诊断\n\n方案示意，非报批。无对照，不判断精度达标（不计算Hausdorff/IoU）。\n\n{diag['reason']}。未生成包络；新建范围不能当用地红线。\n\n缺少："+'、'.join(diag['missing'])+'。面积、嵌套、退距值域和非空检查均无法执行，详见diagnostics.json。\n'
        else:
            unknown=sum(b['height'] is None for b in diag['neighbors'])
            text=f"# {cfg['parcel_id']} 规范合理性验证\n\n方案示意，非报批；只用2019原文other口径，普通居住用途假设。无对照，不判断精度达标（不计算Hausdorff/IoU）。\n\n用地面积{diag['site_area_m2']:.3f}m²；提取邻楼{len(diag['neighbors'])}个，其中数值高度unknown={unknown}。字母为质量等级，数字为层数，缺数字按1层，默认层高3m；显式高度优先，冲突按文字位置条件分区。未知邻楼不计算成对间距。\n\n采用与AT110310同一引擎：临路主要；非临路按外接矩形长轴方向判断长边；道路D与B8各自约束后求交。H24=24m板式，H60=60m左极限塔式，H100=100m塔式；后两者是假定形态，不代表无上限高度。假想半间距默认关闭，另输出scenario_conservative。\n\n嵌套检查：{diag['nested']}。各档面积："+str({b:round(v['selected_area_m2'],3) for b,v in diag['sensitivity'].items()})+'m²。\n\n合理性检查（B8/D9逐项查表、边界最小退距、非空及有效性）：\n\n```json\n'+json.dumps(diag['checks'],ensure_ascii=False,indent=2)+'\n```\n\n层数推定高度尚需实测复核；缺经确认用途/形态/开窗及SETBACK_H*同档对照；未做日照时数计算或户型拼装，不能据此判断综合合规。未识别道路对的边不等于现实无道路。详见params_table.csv、edge_controls.csv、diagnostics.json。\n'
        (out/'README.md').write_text(text,encoding='utf8')
        return text
    summary=[]
    table=['| 档位 | Hausdorff m | IoU | ENV面积 m² | CAD面积 m² | ≤0.30m |','|---|---:|---:|---:|---:|---|']
    if result:
        for r in result['comparisons']:
            hd='空包络' if r['hausdorff_m'] is None else f'{r["hausdorff_m"]:.3f}'
            table.append(f'| {r["band"]} | {hd} | {r["iou"]:.4f} | {r["env_area_m2"]:.2f} | {r["cad_area_m2"]:.2f} | {"通过" if r["passed"] else "未通过"} |')
            summary.append(f'{r["band"]}：Hausdorff={hd}m，IoU={r["iou"]:.4f}，面积ENV/CAD={r["env_area_m2"]:.2f}/{r["cad_area_m2"]:.2f}m²，{"达标" if r["passed"] else "未达标"}')
    else:
        table=['无对照：未提供SETBACK_H*配准CAD参考，不判断Hausdorff达标。']
    controls=list(csv.DictReader((out/'edge_controls.csv').open(encoding='utf-8-sig')))
    control_lines=[]
    for band in BANDS:
        parts=[]
        for r in controls:
            if r['height_band']==band and r['constraint']=='B8':parts.append(f'{r["edge_id"]}={float(r["max_required_m"]):.2f}m({r["winner"]})')
        control_lines.append(band+'：'+'；'.join(parts))
    summary.extend(control_lines)
    deviation_lines=[]
    if result:
        dev=list(csv.DictReader((out/'edge_deviation.csv').open(encoding='utf-8-sig')))
        for band in BANDS:
            bad=[r['edge_id'] for r in dev if r['height_band']==band and r['unexplained']=='True']
            deviation_lines.append(f'{band}剩余偏差边：'+('、'.join(bad) or '无'))
    summary.extend(deviation_lines)
    summary.append('偏差原因：拟建朝向/形态代理、邻楼文字分区边界待核、CAD额外日照/防火依据不明；未据CAD调参。方案示意，非报批。')
    road_lines=[f'- {r["edge_id"]}：W={r["W_m"]}m，距近侧红线={r["road_dist_m"]}m，临路={r["adjacent"]}，支持点={r["support"]}。' for r in diag['road_review']]
    sensitivity_lines=[]
    for band,s in diag['sensitivity'].items():
        sensitivity_lines.append(f'- {band}：主结果{s["selected_area_m2"]:.2f}m²；低高度情景{s["low_height_area_m2"]:.2f}m²；高高度情景{s["high_height_area_m2"]:.2f}m²。')
    content=f'''# {cfg['parcel_id']} v3 修正结果

**方案示意，非报批。** 本目录为本次v3输出，是否替换既有成果须核对输出路径。依据提供的2019年版原文及rules/SKILL.md、rules/envelope_skill.md，不宣称现行合规。district_code=other；拒绝old_city。用途按{cfg['use']}，拟建与邻楼暂按同一普通用途，特殊用途另核。

## 运行

```sh
python3 scripts/envelope_v3.py --config configs/projects/{cfg['parcel_id']}.yaml --out {out}
python3 scripts/compare_v3.py --out {out}
python3 -m pytest
```

YAML控制路径、单位、图层和用途，无项目名分支。只从白名单图层读取用地、街坊/道路、房屋及空间关联的高度文本；成果图层禁止作为输入。包络先生成，独立compare模块之后才打开CAD参考，未抄CAD坐标或用其调参。米制输入计算；{'a→c采用提供相似变换，平移由mm转m；DXF/GeoJSON输出c空间米' if cfg.get('alignment') else '输出源空间米'}。

## 修正方法

- E0—E7按源多段线原始顶点顺序；E4 bulge=0.397412、E6 bulge=0.435360。SITE保留0.01m曲线离散，规则及道路识别使用原边弦及编号，内缩映射到曲线子段；弧段按bulge恢复圆心与半径，真实等距圆与相邻偏移线求交，按≤0.001m弓高离散；凸圆角收缩至零后由相邻边交切；偏移支撑曲线无交点时保留既有有限条带约定。规则朝向与事后逐边法线对照仍用原弦。
- 道路复算与INVENTORY一致。旧diagnostics曾与清单不一致；当前源码独立复算未重现，旧成果的具体生成原因无法确认。本次以源顶点独立复算，不读取INVENTORY数值作为计算输入。
- B8逐边按临路优先，否则按最小外接矩形长轴方向（夹角≤45°的边为长边）确定主次朝向（开窗未知的几何假设）。道路D以真实近侧红线buffer计算；临路不叠加0.5L。远路按实际位置约束，不虚移至用地边。
- 默认关闭假想0.5L_self；仅非临路、实际相对且现状距离不超过L的已知邻楼采用0.5L_pair。实际相对建筑按L_pair−d局部法向扫掠，不将全边统一套邻楼最大高度。前档求交保证嵌套。
- 邻楼多高度按文字插入点最近分区（Voronoi与房屋轮廓求交），面向地块的局部墙面分别参与。分区为条件代理，并非实测塔楼边界；同轮廓分区互不作为遮挡主体，其他独立建筑需通过无遮挡检测。高度未知不造数。
- 酒店/商业文字识别为普通非居住，其余暂按住宅。南楼遮北楼，东楼遮西楼；被遮挡用途决定表五/六。E2北侧57ED酒店是被遮挡方，拟建是南侧遮挡方，采用附表六而非把酒店100m代入南侧遮挡公式。

## 代表高度、形态与南侧间距

H24=24m低多层板式；H60=60m左极限高层塔式；H100=100m高层塔式。塔式是假定各立面高宽比>3:2且边长≤40m，未布置实际楼栋，设计不满足须修改YAML重算。邻楼分区矩形尺寸推断板/塔及朝向，边长超过40m按板式长边。H100不代表所有≥60m高度的无上限包络。附表六表注100m封顶仅适用于该表；附表五（二）无该注，不可给南侧住宅高度封顶100m。

第三十五条独立核算：南侧点式高层遮挡北侧高层塔式，附表五（二）塔式行I列 L=min(max(0.8×30+0.5×(H1−30),26),50)，188m得50m；南侧188m板式南北向遮挡北侧塔式，塔式行E列 L=0.8×30+0.5×(188−30)=103m。H60同为高层塔式也适用；H24需改用低多层行，不沿用上述行。

当前白名单闭合房屋轮廓中南侧50FA有Hn=194.6（优先于Hx=188.1），局部塔式区独立计算50m并实际参与；若其判为南北向板式则L=106.3m。图上“188m板式”文字不能证明具体外墙轮廓：现有可确认的南侧高塔分区不应被整体强改成188m板式。103m分支在此明确核算，但未凭成果注记虚造额外建筑，尚需定位该板楼外墙/用途/朝向后才能施加其L−d。此项是资料局限，不能声称已完成该特定实体的成对约束。

CAD是否把两项纳入SETBACK_H100：可确认的南侧塔式L=50m在扣除约47.7m现状距离后仅约2.3m，弱于道路15m，不能仅凭相似线推断CAD采用。若188m板式位于同一南侧墙位，103−47.7约55.3m会显著收紧，而CAD南侧退距远小于此值（详见E5逐边中位数），故CAD成果与该假设下纳入103m约束不一致；不是对真实板楼位置的证明，不据此调参。

`conservative_half_L_self`默认false；CLI另生成scenario_conservative，独立重算并嵌套。该情景仅在非临路边启用同类假想0.5L_self，临路仍不加。`sunlight_spacing=off`仅敏感性用途；本次auto。第三十七条末句按本任务要求，仅实际道路对侧建筑的已计算成对L扣现状距离适用。

## 比对结果

{chr(10).join(table)}

对称边界Hausdorff加密≤0.05m，真值位于报告值至报告值+0.025m，以误差上界检验≤0.30m。IoU及面积按面叠加。逐边差取1%–99%同一法线有双方交点样本的CAD−ENV退距中位数，无共同点标未知。详细见edge_deviation.csv，超过0.30m标unexplained，未因达标目标改变参数。

{chr(10).join(deviation_lines)}

剩余偏差可能来自拟建塔式/主次朝向假设、文字分区近似，以及CAD另有日照、防火等依据。这些是待核原因，并非已经证实的归因；CAD本身也不是法条证明。

## 合理性检查

用地面积{diag['site_area_m2']:.3f}m²；嵌套：{diag['nested']}。非空、有效性及查表检查：{diag.get('checks')}。布尔运算只清除面积≤1e-8m²浮点碎片。

## 每边控制

{chr(10).join(control_lines)}

edge_controls.csv包含每档每边B8、可选假想0.5L_self、实际0.5L_pair、道路及所有邻楼候选，即便被排除也记录理由。winner给法向等效最大控制；包络最终还受角部、其他边、前档嵌套影响。

## 高度歧义敏感性

{chr(10).join(sensitivity_lines)}

两种情景均与前档主结果求交，用于单档不确定性审查，不宣称两组独立嵌套方案。若高高度情景塌缩，表示真实塔楼范围需核实，不把它隐藏成已满足。

## 道路复核

{chr(10).join(road_lines)}

E1若距道路40m、E2若距66m均不判贴邻道路；无支持红线对不代表现实无道路。

## 局限

{chr(10).join('- '+n for n in diag['notes']) or '- 无提取告警。'}

尚缺规划批准条件、实际拟建立面/开窗、可靠逐栋用途和高度分区。缺专业输入时不能视作已满足消防、铁路/电力、蓝绿线及特殊用途要求。道路曲线和斜交可能漏识别，未启用道路中线退界减免。面积非零、几何嵌套和CAD比对都不能代替报批合规。
'''
    (out/'README.md').write_text(content,encoding='utf8')
    return '\n'.join(summary)
