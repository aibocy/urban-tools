from __future__ import annotations

import html
from pathlib import Path
from shapely.geometry import shape
from .common import DISCLAIMER, polygons


def draw_plan(data, svg_path, failed_buildings=(), points=(), png_path=None):
    """手写 SVG，PIL 可用时另写 PNG；无 matplotlib 依赖。"""
    site = next(shape(f['geometry']) for f in data['features']
                if f['properties']['layer'] == 'SITE_BOUNDARY')
    bounds = [site.bounds]
    x0, y0 = min(b[0] for b in bounds), min(b[1] for b in bounds)
    x1, y1 = max(b[2] for b in bounds), max(b[3] for b in bounds)
    margin = max(x1-x0, y1-y0) * .06
    x0 -= margin
    y0 -= margin
    x1 += margin
    y1 += margin
    scale = min(1000 / (x1-x0), 820 / (y1-y0))
    def xy(p):
        return (70 + (p[0]-x0)*scale, 100 + (y1-p[1])*scale)
    elements = ['<svg xmlns="http://www.w3.org/2000/svg" width="1200" height="1100" viewBox="0 0 1200 1100">',
                '<rect width="1200" height="1100" fill="white"/>',
                '<text x="40" y="30" font-size="21">行列式强排 / 日照方案总平示意（c_7m，米）</text>',
                '<text x="40" y="60" font-size="17">{}</text>'.format(DISCLAIMER)]
    try:
        from PIL import Image, ImageDraw, ImageFont
    except ImportError:
        Image = None
    canvas = None
    if png_path is not None and Image is not None:
        canvas = Image.new('RGB', (1200, 1100), 'white')
        painter = ImageDraw.Draw(canvas)
        font_path = Path('/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc')
        if not font_path.exists():font_path=Path('C:/Windows/Fonts/msyh.ttc')
        font = ImageFont.truetype(str(font_path), 18) if font_path.exists() else ImageFont.load_default()
        painter.text((40, 25), '强排 / 日照方案示意（米）', font=font, fill='black')
        # Windows 中文字体缺失时 SVG 仍保留完整中文声明；PNG 用可读英文声明。
        text = DISCLAIMER if font_path.exists() else 'Concept only; not approval; uncalibrated software'
        painter.text((40, 60), text, font=font, fill='black')
    angle=data.get('properties',{}).get('north_angle_deg',0)
    elements.append(f'<text x="40" y="83" font-size="14">坐标北向推断 {angle:g}°，a→c近单位旋转；收敛角约0.02°未核实；南低北高，同排前后对齐</text>')
    if canvas is not None:
        small_font=ImageFont.truetype(str(font_path),14) if font_path.exists() else font
        painter.text((40,82),f'坐标北向推断 {angle:g}°，坐标北推断，收敛角未核实；同排前后对齐，南低北高',font=small_font,fill='black')
    for layer in ('NEIGHBOR_BLDG', 'SITE_BOUNDARY', 'ENV_H24', 'ENV_H60', 'ENV_H100', 'QP_BLDG', 'QP_UNIT', 'QP_CORE', 'SU_FLOOR', 'SU_UNIT', 'SU_BALCONY'):
        for f in data['features']:
            p = f['properties']
            if p['layer'] != layer:
                continue
            color, fill = '#a8adb5', '#eeeeee'
            if layer == 'SITE_BOUNDARY':
                color, fill = '#222222', 'none'
            elif layer.startswith('ENV_'):
                color, fill = '#c49c30', 'none'
            elif layer == 'QP_BLDG':
                color = '#cc2323' if p['bldg_id'] in failed_buildings else '#207b52'
                fill = '#ffd2d2' if p['bldg_id'] in failed_buildings else ('#a6c7e7' if p['floors']>=20 else '#c6e3b5' if p['floors']>=10 else '#ffe3a1')
            elif layer in ('SU_FLOOR','SU_UNIT','SU_BALCONY'):
                color,fill={'SU_FLOOR':'#197b52','SU_UNIT':'#2563b4','SU_BALCONY':'#de7514'}[layer],'none'
            elif layer == 'QP_UNIT':
                color, fill = '#4287a4', 'none'
            elif layer == 'QP_CORE':
                color, fill = '#7157a4', '#ded2ef'
            for poly in polygons(shape(f['geometry'])):
                coords = [xy(p) for p in poly.exterior.coords]
                dash=' stroke-dasharray="5 3"' if layer=='SU_BALCONY' else ''
                elements.append(('<polygon'+dash+' points="{}" fill="{}" stroke="{}" stroke-width="1.6"/>').format(
                    ' '.join('{:.2f},{:.2f}'.format(*p) for p in coords), fill, color))
                if canvas is not None:
                    painter.polygon(coords, fill=None if fill == 'none' else fill, outline=color)
                for hole in poly.interiors:
                    coords_hole = [xy(p) for p in hole.coords]
                    elements.append('<polygon points="{}" fill="white" stroke="{}"/>'.format(
                        ' '.join('{:.2f},{:.2f}'.format(*p) for p in coords_hole), color))
                    if canvas is not None:
                        painter.polygon(coords_hole, fill='white', outline=color)
    # 标注放在所有轮廓之后，避免被户型/核心筒填充盖住。
    for f in data['features']:
        if f['properties']['layer'] == 'QP_BLDG':
            centre = xy(shape(f['geometry']).centroid.coords[0])
            identifier = f['properties']['bldg_id']
            elements.append('<text x="{}" y="{}" text-anchor="middle" font-size="14">{}</text>'.format(
                *centre, html.escape(identifier)))
            if canvas is not None:
                painter.text((centre[0]-22, centre[1]-10), identifier, font=font, fill='black')
    for p in points:
        x, y = xy((p['x'], p['y']))
        color = '#208457' if p['passed'] else '#e00000'
        elements.append('<circle cx="{}" cy="{}" r="2.5" fill="{}"/>'.format(x, y, color))
        if canvas is not None:
            painter.ellipse((x-2, y-2, x+2, y+2), fill=color)
    w=data.get('properties',{}).get('facade_width')
    if w:
        caption=f"推断坐标北向横轴面宽：高层累加 {w['sum_m']:.3f}m / 红线 {w['redline_width_m']:.3f}×2/3={w['limit_m']:.3f}m；量法待主管部门确认"
        elements.append('<text x="40" y="1050" font-size="15">'+html.escape(caption)+'</text>')
        if canvas is not None:painter.text((40,1050),caption,font=small_font,fill='black')
    for f in data['features']:
        p=f['properties']
        if p['layer']=='QP_UNIT':
            wx,wy=xy(p['window_xy'])
            elements.append(f'<circle cx="{wx}" cy="{wy}" r="2.2" fill="#b40f80"/>')
            if canvas is not None:painter.ellipse((wx-2,wy-2,wx+2,wy+2),fill='#b40f80')
        if p['layer']=='QP_BLDG' and w:
            g=shape(f['geometry']);px,py=xy((g.centroid.x,g.bounds[1]))
            text=f"{p.get('typology','')} {p['floors']}层 宽{g.bounds[2]-g.bounds[0]:.2f}m"
            elements.append(f'<text x="{px}" y="{py+14}" text-anchor="middle" font-size="12">{html.escape(text)}</text>')
            if canvas is not None:painter.text((px,py+3),text,font=small_font,fill='black',anchor='mt')
    footer = '红：存在抽样不达标户；绿：其余拟建；灰：邻栋；紫：核心筒。未采样层未判定。'
    elements.extend(['<text x="40" y="1010" font-size="17">{}</text>'.format(footer),
                     f'<g transform="rotate({angle:g} 1110 165)"><text x="1090" y="140" font-size="18">推断坐标北</text><path d="M1110,205 V150 l-6,12 m6,-12 l6,12" stroke="black" fill="none"/></g>',
                     '<path d="M70,960 h{}" stroke="black" stroke-width="3"/>'.format(20*scale),
                     '<text x="70" y="987" font-size="16">20 m（比例尺）</text>', '</svg>'])
    Path(svg_path).write_text('\n'.join(elements), encoding='utf-8')
    if canvas is not None:
        painter.text((40, 1010), footer if font_path.exists() else 'Red: sampled failures; grey: neighbours; untested floors unclassified', font=font, fill='black')
        painter.text((1070, 140), 'N', font=font, fill='black')
        painter.line((1090, 190, 1090, 150), fill='black', width=3)
        painter.line((70, 960, 70+20*scale, 960), fill='black', width=3)
        painter.text((70, 980), '20 m', font=font, fill='black')
        canvas.save(str(png_path))
    return str(png_path if canvas is not None else svg_path)
