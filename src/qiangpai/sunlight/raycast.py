from __future__ import annotations

import numpy as np
from shapely.geometry import Point
from qiangpai.layout.common import polygons


def compile_obstacle(geometry, height, identifier):
    """一般多边形（含凹边、洞、多部件）的棱柱；入口边按环方向判定。"""
    starts, edges, signs = [], [], []
    for poly in polygons(geometry):
        for i, ring in enumerate([poly.exterior] + list(poly.interiors)):
            coords = np.asarray(ring.coords, dtype=float)
            a, b = coords[:-1], coords[1:]
            signed_area = np.sum(a[:, 0]*b[:, 1]-b[:, 0]*a[:, 1])
            interior_sign = (1 if signed_area > 0 else -1)*(1 if i == 0 else -1)
            starts.extend(a)
            edges.extend(b-a)
            signs.extend([interior_sign]*len(a))
    if not starts:
        raise ValueError('遮挡体 {} 无有效多边形边界'.format(identifier))
    return dict(geometry=geometry, height=float(height), id=identifier,
                starts=np.asarray(starts), edges=np.asarray(edges), signs=np.asarray(signs))


def cross(a, b):
    return a[..., 0]*b[..., 1]-a[..., 1]*b[..., 0]


def visible_minutes(point_xyz, normal_xy, vectors, obstacles, epsilon_m=.001):
    """每个时间片沿太阳方向与棱柱求交，保留本楼自遮挡。

    起点沿墙面外法线移1mm（非沿太阳方向移），防止外皮南窗被本墙误挡。
    起点仍在建筑内部（例如北排户的假设南窗位于本楼内部）时立即自遮挡。
    入射背面直接不受照。每个遮挡体对所有分钟/边用 NumPy 广播求入口距离，
    与射线升至楼顶的水平距离比较；不将边界切触误当成穿过棱柱。
    """
    point = np.asarray(point_xyz, dtype=float)
    normal = np.asarray(normal_xy, dtype=float)
    if normal.shape != (2,) or not np.all(np.isfinite(normal)) or np.linalg.norm(normal) <= 0:
        raise ValueError('窗外法线须为有效二维非零向量')
    normal = normal/np.linalg.norm(normal)
    origin = point[:2]+normal*epsilon_m
    horizontal = np.linalg.norm(vectors[:, :2], axis=1)
    visible = (vectors[:, 2] > 0) & (np.dot(vectors[:, :2], normal) > 1e-10)
    direction = vectors[:, :2]/np.maximum(horizontal[:, None], 1e-15)
    tangent = vectors[:, 2]/np.maximum(horizontal, 1e-15)
    for obstacle in obstacles:
        if obstacle['height'] <= point[2] or not visible.any():
            continue
        geom = obstacle['geometry']
        if geom.contains(Point(origin)):
            visible[:] = False
            break
        reach = (obstacle['height']-point[2])/np.maximum(tangent, 1e-15)
        # 精确多边形距离粗筛；太阳高度越高，最大水平遮挡距离越短。
        if geom.distance(Point(origin)) > np.max(reach[visible]):
            continue
        edge = obstacle['edges'][None, :, :]
        offset = obstacle['starts'][None, :, :]-origin
        d = direction[:, None, :]
        denominator = cross(d, edge)
        safe = np.where(np.abs(denominator) > 1e-12, denominator, 1.)
        distance = cross(offset, edge)/safe
        along = cross(offset, d)/safe
        enters = cross(edge, d)*obstacle['signs'][None, :] > 1e-12
        hits = ((np.abs(denominator) > 1e-12) & enters & (distance >= 0)
                & (along >= -1e-10) & (along <= 1+1e-10))
        nearest = np.min(np.where(hits, distance, np.inf), axis=1)
        visible &= ~(nearest < reach-1e-8)
    return visible


def qualifying_intervals(mask, start_minute=480., step_minutes=1., minimum_minutes=5.):
    """mask 为半开时间片 [t,t+step)，以片中点求照射；只累计足够长的连续段。"""
    mask = np.asarray(mask, dtype=bool)
    changes = np.diff(np.concatenate(([False], mask, [False])).astype(int))
    starts, ends = np.flatnonzero(changes == 1), np.flatnonzero(changes == -1)
    intervals = [(float(start_minute+a*step_minutes), float(start_minute+b*step_minutes))
                 for a, b in zip(starts, ends) if (b-a)*step_minutes >= minimum_minutes-1e-9]
    return sum(b-a for a, b in intervals), intervals
