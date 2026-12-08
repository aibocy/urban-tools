"""Deterministic standalone PNG; verified installed CJK font required."""
from pathlib import Path
import math
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt, font_manager
from matplotlib.patches import Patch
from shapely.geometry import shape
from qiangpai.v2 import DISCLAIMER


def draw_geom(ax,g,color,label=None,fill=False,alpha=1.,style='-'):
    if g.is_empty:return
    if g.geom_type in ('MultiPolygon','GeometryCollection','MultiLineString'):
        for i,p in enumerate(g.geoms):draw_geom(ax,p,color,label if i==0 else None,fill,alpha,style)
    elif g.geom_type=='Polygon':
        x,y=g.exterior.xy
        if fill:ax.fill(x,y,color=color,alpha=alpha,label=label)
        else:ax.plot(x,y,color=color,label=label,alpha=alpha,linestyle=style,lw=1.2)
        for ring in g.interiors:ax.plot(*ring.xy,color=color,lw=.5)
    elif g.geom_type=='LineString':ax.plot(*g.xy,color=color,label=label,alpha=alpha,lw=.8)


def render(data,conditions,cfg,out,reference=None,obstacle_reference=None,registered_redlines=()):
    fonts=[f for f in font_manager.fontManager.ttflist if 'Noto Sans CJK' in f.name]
    if not fonts:raise ValueError('缺系统CJK字体，拒绝产生方块字图')
    font_manager.fontManager.addfont(fonts[0].fname)
    plt.rcParams.update({'font.family':fonts[0].name,'axes.unicode_minus':False})
    fig,ax=plt.subplots(figsize=(16,10));fig.subplots_adjust(right=.64);site=shape(data['site_redline']['geom'])
    seen=set()
    bands=list(cfg['height_tiers']);colors=dict(zip(bands,('#237b36','#245cca','#8e38a4')))
    top_band=bands[-1]
    from shapely.ops import unary_union
    zones=[shape(f['geometry']) for f in conditions['features'] if f['properties']['kind']=='neighbor_exclusion']
    for i,source in enumerate(sorted({f['properties']['source_id'] for f in conditions['features'] if f['properties']['kind']=='neighbor_exclusion'})):
        local=[shape(f['geometry']) for f in conditions['features'] if f['properties']['kind']=='neighbor_exclusion' and f['properties']['source_id']==source and f['properties']['form']=='tower' and f['properties']['h_band']==top_band]
        draw_geom(ax,unary_union(local).intersection(site),plt.get_cmap('tab20')(i%20),'邻栋 '+source+' '+top_band+'塔禁建',True,.12)

    for f in conditions['features']:
        p=f['properties'];g=shape(f['geometry']);kind=p['kind'];label=None
        if kind=='neighbor_exclusion':continue
        elif kind=='special_exclusion':color='#ed9a13';fill=True;alpha=.15;label='特殊设施退让'
        elif kind=='envelope_by_height':color=colors.get(p['h_band'],'blue');fill=False;alpha=1;label=p['h_band']+'包络'
        elif kind=='buildable_by_height':color=colors.get(p['h_band'],'blue');fill=True;alpha=.14;label=p['h_band']+'可建区'
        else:continue
        draw_geom(ax,g,color,label if label not in seen else None,fill,alpha);seen.add(label)
    for r in data['road_redlines']:draw_geom(ax,shape(r['geom']),'#888888','道路' if '道路' not in seen else None);seen.add('道路')
    for b in data['neighbors']:
        status=b['height_status'];label='邻栋高度：'+status
        draw_geom(ax,shape(b['geom']),{'known':'#558866','inferred':'#a79c65','unknown':'#d9534f'}[status],label if label not in seen else None,True,.55);seen.add(label)
    import json
    for scheme in cfg.get('consistency_schemes',[])[:1]:
        for f in json.loads(Path(scheme['path']).read_text())['features']:
            if f['properties'].get('layer')=='QP_BLDG':
                draw_geom(ax,shape(f['geometry']),'#00a4bb','v1.5c楼栋' if 'baseline' not in seen else None,style='--');seen.add('baseline')
    draw_geom(ax,site,'#be2525','红线')
    for r in data['special_setbacks']:draw_geom(ax,shape(r['geom']),'#222222','设施外轮廓' if '设施外轮廓' not in seen else None);seen.add('设施外轮廓')
    if reference:
        for f in reference['features']:
            if f['properties'].get('layer','').startswith('ENV_'):draw_geom(ax,shape(f['geometry']),'#111111','v3既有包络' if 'v3' not in seen else None,style='--');seen.add('v3')
    if obstacle_reference:
        from shapely.affinity import scale
        for f in obstacle_reference['features']:draw_geom(ax,scale(shape(f['geometry']),.001,.001,origin=(0,0)),'#bd1cb5','设施参考' if '设施参考' not in seen else None,style='--');seen.add('设施参考')
    for name,g in registered_redlines:
        if len(registered_redlines)>1:draw_geom(ax,g,'#22b9be',name+'配准红线',style=':')
    x0,y0,x1,y1=site.bounds;pad=max(x1-x0,y1-y0)*.4
    ax.set_xlim(x0-pad,x1+pad);ax.set_ylim(y0-pad,y1+pad)
    ax.set_aspect('equal');ax.set_xlabel('东向 x / m');ax.set_ylabel('北向 y / m')
    a=math.radians(data['north_angle_deg'])
    ax.annotate('北 N',xy=(.9+.1*math.sin(a),.82+.1*math.cos(a)),xytext=(.9,.82),xycoords='axes fraction',ha='center',arrowprops=dict(arrowstyle='->',lw=2))
    ax.text(.93,.79,f"北向 {data['north_angle_deg']}° ({data['north_status']})",transform=ax.transAxes,ha='center',fontsize=8)
    length=20.;xx=x0;yy=y0-pad*.6
    ax.plot([xx,xx+length],[yy,yy],color='black',lw=3);ax.text(xx+length/2,yy+2,'20 m',ha='center')
    empty_bands=[f['properties']['h_band'] for f in conditions['features'] if f['properties']['kind']=='buildable_by_height' and shape(f['geometry']).is_empty]
    if empty_bands:ax.text(.02,.02,'可建区为空：'+', '.join(empty_bands),transform=ax.transAxes,fontsize=9,bbox=dict(facecolor='white',alpha=.8))
    ax.set_title(cfg['project_name']+' 场地条件\n'+DISCLAIMER)
    ax.legend(loc='upper left',bbox_to_anchor=(1.02,1.),fontsize=8,ncol=2 if len(data['neighbors'])>20 else 1);ax.grid(alpha=.15)
    Path(out).parent.mkdir(parents=True,exist_ok=True)
    fig.savefig(out,dpi=180,metadata={'Software':'P1'});plt.close(fig)
    return dict(font=fonts[0].fname,dpi=180,disclaimer=DISCLAIMER)
