from shapely.affinity import translate
from shapely.geometry import mapping
from shapely.ops import unary_union
from qiangpai.v2.health.overlay import covers_tol


def classify(records, tolerance=.001):
    records=sorted(records,key=lambda r:(int(r["src_handle"],16) if all(c in "0123456789abcdefABCDEF" for c in r["src_handle"]) else float("inf"),r["src_handle"]))
    duplicates=[];translations=[];groups=[]
    for i,a in enumerate(records):
        ga=a['geom']
        if ga.geom_type!='Polygon' or ga.is_empty:continue
        for b in records[i+1:]:
            gb=b['geom']
            if gb.geom_type!='Polygon' or gb.is_empty:continue
            delta=(gb.centroid.x-ga.centroid.x,gb.centroid.y-ga.centroid.y)
            if ga.hausdorff_distance(gb)<=tolerance:
                duplicates.append(dict(keep=a['src_handle'],remove=b['src_handle'],hausdorff_m=ga.hausdorff_distance(gb),area_ratio=min(ga.area,gb.area)/max(ga.area,gb.area),tol_m=tolerance,symmetric_difference_m2=ga.symmetric_difference(gb).area,perimeter_m=ga.length,corroboration_limit_m2=ga.length*tolerance,same_layer=a['src_layer']==b['src_layer'],measurement_basis='同位置近重合外轮廓；Hausdorff唯一判据；文字高度另审'))
                b['duplicate_of']=a['src_handle']
                a.setdefault('source_geometry',mapping(ga))
                a['geom']=a['geom'].union(gb)
                a['area_m2']=a['geom'].area
                a.setdefault('merged_handles',[]).append(b['src_handle'])
            elif abs(ga.area-gb.area)<=max(.001,ga.area*1e-7):
                moved=translate(ga,xoff=delta[0],yoff=delta[1])
                if moved.hausdorff_distance(gb)<=tolerance:
                    translations.append(dict(a=a['src_handle'],b=b['src_handle'],layers=[a['src_layer'],b['src_layer']],translation_m=list(delta),distance_m=(delta[0]**2+delta[1]**2)**.5))
        children=[b for b in records if b is not a and b['geom'].geom_type=='Polygon' and b['geom'].area<ga.area-.001 and covers_tol(ga,b['geom'])]
        if len(children)>=2:
            union=unary_union([b['geom'] for b in children])
            if ga.symmetric_difference(union).area<=max(.001,ga.area*.001):
                a['group']=True;groups.append(dict(parent=a['src_handle'],children=[b['src_handle'] for b in children],difference_m2=ga.symmetric_difference(union).area))
    return dict(duplicates=duplicates,translations=translations,groups=groups)
