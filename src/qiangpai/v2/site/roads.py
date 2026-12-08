"""Finite road-edge proximity supplements outward-ray road pairing."""
import math
from shapely.geometry import LineString
from qiangpai.v3.geometry import edges


def classify_adjacent(site, segments, paired, settings):
    angle=settings.get('parallel_angle_deg',5.)
    limit=settings.get('mean_distance_m',1.)
    result=[]
    for edge,original in zip(edges(site),paired):
        matches=[]
        for handle,line in segments:
            if line.length<=0:continue
            a,b=line.coords[0],line.coords[-1]
            dot=abs(((b[0]-a[0])*edge['t'][0]+(b[1]-a[1])*edge['t'][1])/line.length)
            delta=math.degrees(math.acos(min(1.,dot)))
            projected=[(q[0]-edge['a'][0])*edge['t'][0]+(q[1]-edge['a'][1])*edge['t'][1] for q in (a,b)]
            lo=max(0.,min(projected));hi=min(edge['length'],max(projected))
            if hi<=lo:continue
            distances=[edge['line'].interpolate(lo+(hi-lo)*i/10).distance(line) for i in range(11)]
            mean=sum(distances)/len(distances)
            if delta<=angle+1e-9 and mean<=limit+1e-9:matches.append((mean,handle,line,delta,hi-lo))
        row=dict(original)
        row['adjacency_evidence']=[]
        for mean,handle,line,delta,overlap in sorted(matches,key=lambda v:(-v[4],v[0],v[1])):
            row['adjacency_evidence'].append(dict(handle=handle,mean_distance_m=mean,angle_deg=delta,measurement='有限道路边与红线边共同投影区间11点平均',overlap_length_m=overlap))
        if matches:
            mean,handle,line,delta,overlap=min(matches,key=lambda v:(-v[4],v[0],v[1]))
            row.update(adjacent=True,near=line,road_dist_m=mean,adjacency_basis='有限红线边与道路边线夹角及平均距离')
            if row.get('W_m') is None:
                row.update(W_m=settings.get('unpaired_width_m'),width_source='配置：已确认道路宽；未由射线配出远边',pair=[handle],support=11)
        result.append(row)
    return result
