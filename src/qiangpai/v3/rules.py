"""2019 supplied text, tables 5(ii), 6, 8 and 9; no CAD calibration."""
import re
import warnings


_BAND_RE = re.compile(r'^H(\d+(?:\.\d+)?)$')


def band_height(band):
    """Numeric height (m) encoded in a band key such as 'H24' or 'H18.6'; None if not parseable."""
    m = _BAND_RE.match(str(band or '').strip().upper())
    return float(m.group(1)) if m else None


def road_height_column(height):
    """附表九 height columns: 0 = H≤24, 1 = 24<H<60, 2 = H≥60."""
    if height <= 24:
        return 0
    if height < 60:
        return 1
    return 2


def proposed_highrise_proxy(height):
    """Existing engine proxy for the proposed building: 层数 ≈ H/3, 居住高层 = 10 层及以上."""
    return height / 3 >= 10

BANDS = ('H24', 'H60', 'H100')

def district(code, authorized=False, parcel_id=None):
    # parcel_id 保留以兼容调用，不再作为旧城白名单。
    if code == "old_city" and authorized:
        return
    if code != 'other':
        warnings.warn('拒绝非 other 区位（包括 old_city），不得静默套用旧城表', UserWarning)
        raise ValueError('district_code 必须为 other')

def b8(band, orientation, use='residential', height=24, highrise=None):
    known = band in (*BANDS, 'H10', 'H40')
    if (not known and band_height(band) is None) or orientation not in ('主要', '次要') or use not in ('residential', 'nonresidential'):
        raise ValueError('不支持的附表八输入')
    if highrise is None:
        if known:
            low = band in ('H10', 'H24')
        else:
            # Arbitrary height: same proxy the engine uses for the proposed building (H/3 ≥ 10 ⇒ 高层).
            # For H10/H24/H40/H60/H100 this agrees with the band-name rule above.
            low = not proposed_highrise_proxy(height if height else band_height(band))
    else:
        low = not highrise
    if low:
        return max(.3 * height, 6) if orientation == '主要' else max(.25 * height, 4)
    return 10. if orientation == '次要' and use == 'residential' else 12.

def d9(width, band, district_code='other', authorized=False, parcel_id=None):
    district(district_code, authorized, parcel_id)
    # 附表九 height column follows the numeric height in the band key.
    # Do not use BANDS.index: BANDS=('H24','H60','H100') would put H60 in the
    # 24<H<60 column. H10 (10 m) and H40 (40 m) keep their own heights:
    # H10 → H≤24, H40 → 24<H<60, H60 → H≥60.
    h = band_height(band)
    if h is None:
        raise ValueError('道路宽度/高度档无效')
    col = road_height_column(h)
    if width <= 0:
        raise ValueError('道路宽度/高度档无效')
    if district_code == 'old_city':
        return ((3,5,10) if width<=15 else (5,8,13) if width<40 else (8,10,15))[col]
    return ((5, 8, 13) if width <= 15 else (8, 10, 15) if width < 40 else (10, 15, 20))[col]

# Rows: low NS, low EW, slab NS, slab EW, tower. Columns A..J.
# m=a*H with lower bound; p=a*30+b*(H-30), optional lower/upper bounds.
RES = [
 'm1.1,8 6 m.8,6 m.5,6 p1.1,.8 9 p.8,.5 p.5,.3 ambiguous 15',
 'm.8,6 m.5,6 6 m.8,8 p.8,.5 p.5,.3 9 p.8,.5,26 18 p.5,.3,18,50',
 'm1.1,15 9 m.8,9 m.5,9 p1.1,.8 13 p.8,.5 p.5,.3,18 p.8,.5,26,50 18',
 'm.8,9 m.5,9 9 m.8,15 p.8,.5 p.5,.3,18 13 p.8,.5,26 18 p.5,.3,18,50',
 'm.8,9 9 m.5,9 m.8,9 p.8,.5 18 p.5,.3 p.8,.5,26 p.8,.5,26,50 p.5,.3,26,50']
OLD_RES = [
 'm.8,8 6 m.5,6 m.3,6 p.8,.5 9 p.5,.3 p.3,.1 p.5,.3,18,50 9',
 'm.5,6 m.3,6 6 m.5,8 p.5,.3 p.3,.1 9 p.5,.3,18 15 p.3,.1,15,50',
 'm.8,12 9 m.5,9 m.3,9 p.8,.5 13 p.5,.3 p.3,.1,13 p.5,.3,18,50 13',
 'm.5,9 m.3,9 9 m.5,12 p.5,.3 p.3,.1,13 13 p.5,.3,18 15 p.3,.1,15,50',
 'm.5,9 9 m.3,9 m.5,9 p.5,.3 15 p.3,.1,13 p.5,.3,18 p.5,.3,18,50 p.3,.1,18,50']


def is_highrise(use, height, floors=None):
    if use == 'residential':
        if floors is None:
            raise ValueError('居住高层判定须给层数，不能用24m替代')
        return floors >= 10
    return height > 24

NONRES = [
 'm.5,8 6 m.4,6 m.3,6 m.5,12 9 m.4,9 m.3,9 m.4,9 9',
 'm.4,6 m.3,6 6 m.4,8 m.4,9 m.3,9 9 m.4,12 15 m.3,15',
 '12 9 9 9 m.5,15 13 m.4,15 m.3,13 m.4,15 13',
 '9 9 9 12 m.4,15 m.3,13 13 m.4,15 15 m.3,15',
 '9 9 9 9 m.4,15 15 m.3,13 m.4,15 m.4,15 m.3,15']
ROW_NAMES = ['低多层南北向', '低多层东西向', '高层板式南北向', '高层板式东西向', '高层塔式']

def spacing(use, row, col, height, district_code="other", authorized=False, parcel_id=None):
    district(district_code, authorized, parcel_id)
    if use not in ('residential', 'nonresidential') or not 0 <= row < 5 or not 0 <= col < 10 or height <= 0:
        raise ValueError('间距表输入无效')
    token = ((OLD_RES if district_code == 'old_city' else RES) if use == 'residential' else NONRES)[row].split()[col]
    cite = (('附表五（一）旧城区居住' if district_code == 'old_city' else '附表五（二）其他地区居住') if use == 'residential' else '附表六民用非居住') + f'：被遮挡{ROW_NAMES[row]}行/遮挡{chr(65+col)}列'
    if token == 'ambiguous':
        return None, cite, '原文H变量及末尾顿号疑义，停止此分支'
    h = min(height, 100) if use == 'nonresidential' and col >= 4 else height
    if token[0] not in 'mp':
        return float(token), cite, f'L≥{token}'
    nums = list(map(float, token[1:].split(',')))
    a, b = nums[:2]
    if token[0] == 'm':
        value = max(a*h, b); formula = f'max({a}×{h},{b})'
    else:
        value = a*30+b*(h-30); formula = f'{a}×30+{b}×({h}-30)'
        if len(nums)>2: value=max(value, nums[2]); formula=f'max({formula},{nums[2]})'
        if len(nums)>3: value=min(value, nums[3]); formula=f'min({formula},{nums[3]})'
    return value, cite, formula
