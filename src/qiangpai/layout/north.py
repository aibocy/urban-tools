"""唯一北向参数：从图面+Y顺时针到推断坐标北向的角度，未实测配准。"""
import math
import numpy as np
from shapely import affinity


def rotate_xy(xy,north_angle_deg=0):
    a=math.radians(north_angle_deg);c,s=math.cos(a),math.sin(a)
    x,y=xy
    return (c*x+s*y,-s*x+c*y)


def to_world(geometry,north_angle_deg=0):
    if north_angle_deg==0:return geometry
    return affinity.rotate(geometry,-north_angle_deg,origin=(0,0))


def to_north(geometry,north_angle_deg=0):
    if north_angle_deg==0:return geometry
    return affinity.rotate(geometry,north_angle_deg,origin=(0,0))


def rotate_vectors(vectors,north_angle_deg=0):
    result=np.array(vectors,copy=True);a=math.radians(north_angle_deg);c,s=math.cos(a),math.sin(a)
    result[...,0]=c*vectors[...,0]+s*vectors[...,1]
    result[...,1]=-s*vectors[...,0]+c*vectors[...,1]
    return result
