import math
import re
import numpy as np
from shapely.affinity import affine_transform


class IngestError(ValueError):
    def __init__(self, code, message):
        self.code=code
        super().__init__(code+': '+message)


def similarity(source, target, max_rmse_m=.1):
    a=np.asarray(source,dtype=float);b=np.asarray(target,dtype=float)
    if a.shape!=b.shape or len(a)<2:
        raise IngestError('REGISTRATION_POINTS','至少两对等长控制点')
    ac=a-a.mean(axis=0);bc=b-b.mean(axis=0)
    denom=np.sum(ac*ac)
    if denom<=0:raise IngestError('REGISTRATION_POINTS','控制点重合')
    u,s,vt=np.linalg.svd(ac.T@bc)
    fix=np.eye(2);fix[-1,-1]=np.linalg.det(vt.T@u.T)
    r=vt.T@fix@u.T;scale=float(np.sum(s*np.diag(fix))/denom)
    t=b.mean(axis=0)-scale*r@a.mean(axis=0)
    residual=(a@(scale*r).T+t)-b
    rmse=float(np.sqrt(np.mean(np.sum(residual**2,axis=1))))
    result=dict(scale=scale,R=r.tolist(),t=t.tolist(),rotation_rad=math.atan2(r[1,0],r[0,0]),
                rmse_m=rmse,residuals_m=residual.tolist(),source_points_m=a.tolist(),target_points_m=b.tolist())
    if rmse>max_rmse_m:raise IngestError('REGISTRATION_RMSE',f'{rmse} m > {max_rmse_m} m')
    return result


def match_rings(source,target):
    a=np.asarray(source); b=np.asarray(target)
    if len(a)!=len(b):raise IngestError('REGISTRATION_POINTS','红线顶点数不同，须提供控制点')
    candidates=[]
    for q in (b,b[::-1]):
        for k in range(len(q)):
            try:candidates.append(similarity(a,np.roll(q,k,axis=0),float('inf')))
            except IngestError:pass
    result=min(candidates,key=lambda c:c['rmse_m'])
    if result['rmse_m']>.1:raise IngestError('REGISTRATION_RMSE',str(result['rmse_m']))
    return result


def apply(g, t):
    r=t['R'];s=t['scale'];x,y=t['t']
    return affine_transform(g,[s*r[0][0],s*r[0][1],s*r[1][0],s*r[1][1],x,y])


def survey_labels(texts, max_pair_distance_m=10., alignment_tol_m=2.):
    """Pair separate aligned X/Y text without mistaking Hx for survey X.

    Text insertion is retained as a candidate anchor, never silently assumed to
    be the measured point. Fit residual and a common target datum gate its use.
    """
    axes={'X':[], 'Y':[]};result=[]
    pattern=r'(?<![A-Za-z])([XY])\s*[=＝]\s*([+-]?\d+(?:\.\d+)?)'
    for i,item in enumerate(texts):
        values={axis.upper():float(value) for axis,value in re.findall(pattern,item['text'],re.I)}
        if len(values)==2:
            result.append(dict(drawing_xy=item['position'],survey_xy=[values['Y'],values['X']],raw_text=item['text'],text_indices=[i],anchor_basis='文字插入点候选，须经残差验证'))
        else:
            for axis,value in values.items():axes[axis].append((i,item,value))
    candidates=[]
    for ix,x,vx in axes['X']:
        for iy,y,vy in axes['Y']:
            dx=abs(x['position'][0]-y['position'][0]);dy=abs(x['position'][1]-y['position'][1])
            distance=math.hypot(dx,dy)
            if distance<=max_pair_distance_m and min(dx,dy)<=alignment_tol_m and x.get('layer')==y.get('layer'):
                candidates.append((distance,ix,iy,x,y,vx,vy))
    used=set()
    for _,ix,iy,x,y,vx,vy in sorted(candidates,key=lambda v:v[:3]):
        if ix in used or iy in used:continue
        used.update((ix,iy))
        result.append(dict(drawing_xy=x['position'],survey_xy=[vy,vx],raw_text=x['text']+' / '+y['text'],text_indices=[ix,iy],anchor_basis='相邻对齐文字配对；插入点候选须经残差验证'))
    return result


def control_registration(controls, ring_transform, target_control_transform=None):
    """Survey is a common reference; conjugate into the target drawing frame."""
    fitted=similarity([p['drawing_xy'] for p in controls],[p['survey_xy'] for p in controls])
    if target_control_transform is None:
        # No shared verified survey target: retain diagnostic, not an invented datum.
        return None,fitted
    a=target_control_transform
    r=np.asarray(a['R']);fr=np.asarray(fitted['R'])
    result=dict(fitted)
    rr=r.T@fr;ss=fitted['scale']/a['scale']
    tt=r.T@(np.asarray(fitted['t'])-a['t'])/a['scale']
    result.update(R=rr.tolist(),scale=ss,t=tt.tolist(),rotation_rad=math.atan2(rr[1,0],rr[0,0]))
    return result,fitted


def anchor_labels(pairs,texts,anchors,tolerance_m=.25):
    """Require CAD POINT or LEADER attachment; residual alone proves no anchor.

    LEADER attachment is its annotation end; drawing_xy is its arrowhead.
    POINT attachment and measured point coincide. Never use text insertion as
    measured coordinates, even when an accidental fit has a small residual.
    """
    result=[]
    for pair in pairs:
        matches=[]
        for anchor in anchors:
            gap=min(math.dist(texts[i]['position'],anchor['attachment_xy']) for i in pair['text_indices'])
            if gap<=tolerance_m:matches.append((gap,anchor))
        if not matches:continue
        _,anchor=min(matches,key=lambda v:v[0])
        result.append(dict(pair,drawing_xy=anchor['drawing_xy'],anchor_verified=True,anchor_basis=anchor['kind'],anchor_handle=anchor['handle']))
    return result
