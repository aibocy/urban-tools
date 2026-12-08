from __future__ import annotations

import calendar
import math
from datetime import date
import numpy as np

SOURCE = 'https://gml.noaa.gov/grad/solcalc/solareqns.PDF'


def solar_terms(day):
    """NOAA 谐波近似，按当日正午固定赤纬/EoT，保证真太阳时日出日落对称。

    来源 NOAA General Solar Position Calculations。太阳圆心几何高度；不加
    大气折射/太阳半径，不宣称已标定±3min。年内日序及闰年分母明确处理。
    """
    day = date.fromisoformat(day) if isinstance(day, str) else day
    gamma = 2 * math.pi / (366 if calendar.isleap(day.year) else 365) * (day.timetuple().tm_yday - 1)
    c, s = math.cos, math.sin
    eot = 229.18*(.000075+.001868*c(gamma)-.032077*s(gamma)-.014615*c(2*gamma)-.040849*s(2*gamma))
    decl = (.006918-.399912*c(gamma)+.070257*s(gamma)-.006758*c(2*gamma)+.000907*s(2*gamma)
            -.002697*c(3*gamma)+.00148*s(3*gamma))
    return math.degrees(decl), eot


def true_to_mean_minutes(true_minutes, day):
    """地方真太阳时 = 地方平太阳时 + EoT，故平太阳时 = 真太阳时 - EoT。"""
    return np.asarray(true_minutes) - solar_terms(day)[1]


def true_to_beijing_minutes(true_minutes, longitude, day):
    """东经为正；分钟不取模，跨日保留日偏移。

    地方平太阳时 M = 北京时间 B + 4(λ-120)；真太阳时 T=M+EoT。
    所以 B=T+4(120-λ)-EoT。广州位于120°以西，正午应晚于北京时间12点；
    不可把经度项写成负号。NOAA: time_offset=EoT+4λ-60*timezone。
    """
    return true_to_mean_minutes(true_minutes, day) + 4*(120-longitude)


def beijing_to_true_minutes(beijing_minutes, longitude, day):
    return np.asarray(beijing_minutes) + 4*(longitude-120) + solar_terms(day)[1]


def sun_vectors(day, latitude, true_minutes, north_angle_deg=0):
    """返回东、北、上单位向量；方位角由正北顺时针。输入明确为真太阳时。"""
    decl = math.radians(solar_terms(day)[0])
    lat = math.radians(latitude)
    hour = np.radians(np.asarray(true_minutes, dtype=float)/4 - 180)
    east = -math.cos(decl)*np.sin(hour)
    north = math.cos(lat)*math.sin(decl)-math.sin(lat)*math.cos(decl)*np.cos(hour)
    up = math.sin(lat)*math.sin(decl)+math.cos(lat)*math.cos(decl)*np.cos(hour)
    from qiangpai.layout.north import rotate_vectors
    return rotate_vectors(np.stack((east, north, up), axis=-1),north_angle_deg)


def solar_position(day, latitude, true_minutes):
    vectors = sun_vectors(day, latitude, true_minutes)
    altitude = np.degrees(np.arcsin(np.clip(vectors[..., 2], -1, 1)))
    azimuth = np.degrees(np.arctan2(vectors[..., 0], vectors[..., 1])) % 360
    return altitude, azimuth


def sunrise_sunset_true_minutes(day, latitude):
    """几何太阳圆心高度0°，不含折射；极昼/极夜返回 None。"""
    decl = math.radians(solar_terms(day)[0])
    cosine = -math.tan(math.radians(latitude))*math.tan(decl)
    if not -1 <= cosine <= 1:
        return None
    delta = math.degrees(math.acos(cosine))*4
    return 720-delta, 720+delta
