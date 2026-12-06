#!/usr/bin/env python3
"""
GFS aviation hazard charts for India.

Products (each at 0830 / 1130 / 1430 / 1730 IST = 03 / 06 / 09 / 12 UTC):
  icing_fl140     icing severity at FL140
  icing_fl180     icing severity at FL180
  cat_fl210_240   worst GTG turbulence (EDR) between FL210 and FL240
  cat_fl270_300   worst GTG turbulence (EDR) between FL270 and FL300

Data: NOAA GFS 0.25 deg (pgrb2, AWS open-data mirror). NOAA's own global
icing/GTG (WAFS) files are restricted, so both products are derived here:
  icing  supercooled cloud liquid water at 600 hPa (FL140) / 500 hPa (FL180), -20..0 C
  CAT    Ellrod-Knapp TI1 (vertical wind shear x deformation), 500-400 / 400-300 hPa, ~1 deg smoothed winds
Guidance only, not official WAFS.

Usage:  python make_charts.py OUT_DIR
Writes  OUT_DIR/latest.json, OUT_DIR/YYYYMMDD/<product>_<HHMM>.png, OUT_DIR/index.html
Env:    TEST_SYNTHETIC=1  -> plot made-up fields (no download), for local testing
        NO_MAP=1          -> skip coastlines/borders (no Natural Earth download)
"""
import datetime as dt
import json
import os
import re
import shutil
import sys
import tempfile
import time
import urllib.parse

import numpy as np
import requests
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

OUT = sys.argv[1] if len(sys.argv) > 1 else 'out'
W, E, S, N = 60.0, 100.0, 5.0, 38.0          # India + surroundings
VALID_UTC = [3, 6, 9, 12]                     # 0830 1130 1430 1730 IST
IST = dt.timedelta(hours=5, minutes=30)
MAX_FH = 72
AWS = 'https://noaa-gfs-bdp-pds.s3.amazonaws.com'
NOTE = ('Derived from NOAA GFS 0.25 deg: icing from supercooled cloud liquid water (-20 to 0 C); '
        'CAT from the Ellrod-Knapp index (vertical wind shear x deformation). Guidance only, not official WAFS')
UA = {'User-Agent': 'gfs-aviation-charts/1.0 (github actions)'}

PRODUCTS = {
    'icing_fl140':   dict(kind='icing', fls=[140],                label='ICING FL140'),
    'icing_fl180':   dict(kind='icing', fls=[180],                label='ICING FL180'),
    'cat_fl210_240': dict(kind='turb',  fls=[210, 220, 230, 240], label='CAT FL210-240'),
    'cat_fl270_300': dict(kind='turb',  fls=[270, 280, 290, 300], label='CAT FL270-300'),
}

SYNTH = os.environ.get('TEST_SYNTHETIC') == '1'
NO_MAP = os.environ.get('NO_MAP') == '1'


def log(*a):
    print(*a, flush=True)


def fl_to_hpa(fl):
    """ICAO standard atmosphere pressure (hPa) for a flight level (troposphere)."""
    h = fl * 100 * 0.3048
    return 1013.25 * (1 - 0.0065 * h / 288.15) ** 5.25588


# ───────────────────────────────────────────────────────────── data (GFS 0.25 on AWS)
LEVELS = {'pgrb2': [600, 500, 400, 300]}
VARS = ['TMP', 'RH', 'VVEL', 'CLMR', 'UGRD', 'VGRD', 'HGT']


def gfs_url(run, fh, kind):
    d, hh = run.strftime('%Y%m%d'), run.strftime('%H')
    return f'{AWS}/gfs.{d}/{hh}/atmos/gfs.t{hh}z.{kind}.0p25.f{fh:03d}'


_idx = {}


def idx(url):
    if url not in _idx:
        try:
            r = requests.get(url + '.idx', headers=UA, timeout=60)
            _idx[url] = [l.split(':') for l in r.text.strip().splitlines()] if r.ok else None
        except requests.RequestException:
            _idx[url] = None
    return _idx[url]


def available(run, fh):
    return all(idx(gfs_url(run, fh, k)) for k in LEVELS)


def fetch_messages(url, want, dest):
    """Byte-range download of the idx lines for which want(var, level) is true."""
    lines = idx(url)
    starts = [int(l[1]) for l in lines]
    sel = [i for i, l in enumerate(lines) if want(l[3], l[4])]
    with open(dest, 'wb') as f:
        for i in sel:
            end = starts[i + 1] - 1 if i + 1 < len(starts) else ''
            for attempt in range(3):
                try:
                    r = requests.get(url, headers={**UA, 'Range': f'bytes={starts[i]}-{end}'}, timeout=120)
                    if r.status_code in (200, 206):
                        f.write(r.content)
                        break
                except requests.RequestException:
                    pass
                time.sleep(2 * (attempt + 1))
            else:
                raise IOError(f'range download failed: {url} {lines[i][3]} {lines[i][4]}')
    return len(sel)


def load(run, fh, tmp):
    """Return {(VAR, hPa): 2-D array}, plus 'PSFC', lats, lons for the India box."""
    import pygrib
    fields, lats, lons = {}, None, None
    for kind, levs in LEVELS.items():
        url = gfs_url(run, fh, kind)
        names = {f'{p} mb' for p in levs}
        dest = os.path.join(tmp, f'{kind}.grib2')
        n = fetch_messages(url, lambda v, l: (v in VARS and l in names) or (kind == 'pgrb2' and v == 'PRES' and l == 'surface'), dest)
        log(f'    {kind}: {n} fields')
        for m in pygrib.open(dest):
            data, la, lo = m.data(lat1=S, lat2=N, lon1=W, lon2=E)
            lats, lons = la, lo
            key = 'PSFC' if m.typeOfLevel == 'surface' else (m.shortName.upper(), int(m.level))
            fields[key] = np.asarray(data, dtype=float)
        os.remove(dest)
    # pygrib short names -> idx names
    rename = {'T': 'TMP', 'R': 'RH', 'W': 'VVEL', 'CLWMR': 'CLMR', 'U': 'UGRD', 'V': 'VGRD', 'GH': 'HGT'}
    fields = {(rename.get(k[0], k[0]), k[1]) if isinstance(k, tuple) else k: v for k, v in fields.items()}
    return fields, lats, lons


# ───────────────────────────────────────────────────────────── diagnostics
SMOOTH = 5                                            # grid points (0.25 deg) for the wind smoothing
CAT_LAYERS = {(210, 240): (500, 400), (270, 300): (400, 300)}
def icing(f, p):
    """Icing category 0-4 at pressure level p (hPa), from supercooled liquid water.

    LWC (g/m3) = cloud liquid mixing ratio x air density, only where -20 C <= T <= 0 C.
      trace >= 0.01, light >= 0.05, moderate >= 0.15, severe >= 0.30 g/m3
    Saturated ascent (RH >= 90 %, omega <= -0.1 Pa/s) with no resolved cloud water still counts as trace.
    """
    t = f[('TMP', p)] - 273.15
    rho = p * 100.0 / (287.05 * f[('TMP', p)])
    lwc = np.maximum(f[('CLMR', p)], 0) * rho * 1000.0
    cat = np.zeros_like(t)
    for thr, c in ((0.01, 1), (0.05, 2), (0.15, 3), (0.30, 4)):
        cat = np.where(lwc >= thr, c, cat)
    cat = np.where((cat == 0) & (f[('RH', p)] >= 90) & (f[('VVEL', p)] <= -0.1), 1, cat)
    cat = np.where((t > 0) | (t < -20), 0, cat)
    return cat


def ellrod(f, p1, p2, lats, lons):
    """Ellrod-Knapp turbulence index TI1 = VWS x DEF between levels p1 (lower) and p2 (upper), in 1e-7 s^-2."""
    R = 6.371e6
    lat = np.deg2rad(lats)
    dlat = np.deg2rad(np.gradient(lats, axis=0))
    dlon = np.deg2rad(np.gradient(lons, axis=1))
    dy, dx = R * dlat, R * np.cos(lat) * dlon
    from scipy.ndimage import uniform_filter
    sm = lambda a: uniform_filter(a, size=SMOOTH, mode='nearest')   # ~1 deg, close to the grids TI1 was tuned on
    u1, v1, u2, v2 = sm(f[('UGRD', p1)]), sm(f[('VGRD', p1)]), sm(f[('UGRD', p2)]), sm(f[('VGRD', p2)])
    u, v = (u1 + u2) / 2, (v1 + v2) / 2
    dudx, dvdx = np.gradient(u, axis=1) / dx, np.gradient(v, axis=1) / dx
    dudy, dvdy = np.gradient(u, axis=0) / dy, np.gradient(v, axis=0) / dy
    deform = np.hypot(dudx - dvdy, dvdx + dudy)
    dz = np.maximum(f[('HGT', p2)] - f[('HGT', p1)], 200.0)
    vws = np.hypot(u2 - u1, v2 - v1) / dz
    return vws * deform * 1e7


def product(kind, fls, f, lats, lons):
    """Field to plot (negative = below terrain) and the levels used."""
    psfc = f['PSFC'] / 100.0
    if kind == 'icing':
        p = min([600, 500], key=lambda q: abs(q - fl_to_hpa(fls[0])))
        return np.where(psfc < p + 10, -1.0, icing(f, p)), [p]
    levs = CAT_LAYERS[tuple(fls[::len(fls) - 1])]                    # ~100-hPa layer spanning the band
    ti = ellrod(f, levs[0], levs[1], lats, lons)
    return np.where(psfc < levs[0] + 40, -1.0, ti), levs      # lower level within 40 hPa of the ground


# ───────────────────────────────────────────────────────────── plotting
ICE_BOUNDS = [0.5, 1.5, 2.5, 3.5, 10]
ICE_COLORS = ['#a6d8ff', '#3a8ee6', '#ff9f1c', '#d62828']
ICE_LABELS = ['Trace', 'Light', 'Moderate', 'Severe']
TURB_BOUNDS = [4, 8, 12, 1e4]
TURB_COLORS = ['#ffe066', '#ff9f1c', '#d62828']
TURB_LABELS = ['Light (TI 4-8)', 'Moderate (TI 8-12)', 'Severe (TI >12)']

_borders = None


def india_borders():
    """Country outlines from Natural Earth's India point-of-view boundaries."""
    global _borders
    if _borders is None:
        _borders = []
        try:
            import cartopy.io.shapereader as shp
            path = shp.natural_earth(resolution='10m', category='cultural', name='admin_0_countries_ind')
            _borders = list(shp.Reader(path).geometries())
        except Exception as e:  # never fall back to a different point of view
            log('  borders unavailable, drawing coastlines only:', e)
    return _borders


def plot(field, lats, lons, kind, title, subtitle, path):
    import cartopy.crs as ccrs
    import cartopy.feature as cfeature
    fig = plt.figure(figsize=(7.2, 6.4), dpi=130)
    ax = plt.axes(projection=ccrs.PlateCarree())
    ax.set_extent([W, E, S, N], crs=ccrs.PlateCarree())
    ax.set_facecolor('#f4f6f8')

    if field is not None:
        below = np.ma.filled(field, 0) < 0                       # level below terrain
        if below.any():
            ax.pcolormesh(lons, lats, np.ma.masked_where(~below, below.astype(float)),
                          cmap=ListedColormap(['#b8b8b8']), shading='auto', transform=ccrs.PlateCarree(), zorder=1)
        bounds, colors = (ICE_BOUNDS, ICE_COLORS) if kind == 'icing' else (TURB_BOUNDS, TURB_COLORS)
        vals = np.ma.masked_where(np.ma.filled(field, 0) < bounds[0], field)
        ax.pcolormesh(lons, lats, vals, cmap=ListedColormap(colors), norm=BoundaryNorm(bounds, len(colors)),
                      shading='auto', transform=ccrs.PlateCarree(), zorder=2)
    else:
        ax.text(0.5, 0.5, 'DATA NOT AVAILABLE', transform=ax.transAxes, ha='center', va='center',
                fontsize=16, color='#888', weight='bold', zorder=5)

    if not NO_MAP:
        ax.add_feature(cfeature.COASTLINE.with_scale('50m'), linewidth=0.7, edgecolor='#222', zorder=3)
        geoms = india_borders()
        if geoms:
            ax.add_geometries(geoms, ccrs.PlateCarree(), facecolor='none', edgecolor='#444', linewidth=0.5, zorder=3)
    gl = ax.gridlines(draw_labels=True, linewidth=0.3, color='#999', linestyle=':', zorder=4)
    gl.top_labels = gl.right_labels = False
    gl.xlabel_style = gl.ylabel_style = {'size': 7}

    labels = ICE_LABELS if kind == 'icing' else TURB_LABELS
    colors = ICE_COLORS if kind == 'icing' else TURB_COLORS
    handles = [Patch(facecolor=c, edgecolor='#555', label=l) for c, l in zip(colors, labels)]
    handles.append(Patch(facecolor='#b8b8b8', edgecolor='#555', label='Below terrain'))
    ax.legend(handles=handles, loc='lower left', fontsize=7, framealpha=0.9)

    ax.set_title(title, fontsize=12, weight='bold', loc='left')
    ax.annotate(subtitle, xy=(0, -0.075), xycoords='axes fraction', fontsize=6.5, color='#444', annotation_clip=False)
    fig.savefig(path, bbox_inches='tight', pad_inches=0.08)
    plt.close(fig)


# ───────────────────────────────────────────────────────────── main
def recent_runs(now, back=10):
    """Most recent GFS cycles (newest first) that could already be published."""
    t = now.replace(minute=0, second=0, microsecond=0)
    t -= dt.timedelta(hours=t.hour % 6)
    return [t - dt.timedelta(hours=6 * i) for i in range(back)]


def synthetic(kind, run, fh):
    lats = np.arange(N, S - 0.01, -0.25)
    lons = np.arange(W, E + 0.01, 0.25)
    lo, la = np.meshgrid(lons, lats)
    blob = np.exp(-(((lo - 78 - fh / 6) / 6) ** 2 + ((la - 26) / 4) ** 2))
    f = blob * (4.4 if kind == 'icing' else 0.6)
    f = np.where((la > 31) & (lo > 78) & (lo < 95), -1.0, f)   # fake Himalaya below-terrain
    return np.ma.asarray(f), la, lo


def main():
    os.makedirs(OUT, exist_ok=True)
    now = dt.datetime.now(dt.timezone.utc).replace(tzinfo=None)
    ist_today = (now + IST).date()
    days = [ist_today, ist_today + dt.timedelta(days=1)]
    runs = recent_runs(now, back=6)
    status = {'generated_utc': now.strftime('%Y-%m-%dT%H:%MZ'), 'domain': [W, E, S, N], 'note': NOTE, 'dates': {}}
    tmp = tempfile.mkdtemp()
    cache = {}

    def get(run, fh):
        if (run, fh) not in cache:
            cache[(run, fh)] = None
            if SYNTH:
                cache[(run, fh)] = 'synthetic'
            elif available(run, fh):
                log(f'  GFS {run:%Y%m%d %HZ} +{fh}h')
                try:
                    cache[(run, fh)] = load(run, fh, tmp)
                except Exception as e:
                    log('    failed:', e)
        return cache[(run, fh)]

    for day in days:
        dkey = day.strftime('%Y%m%d')
        ddir = os.path.join(OUT, dkey)
        os.makedirs(ddir, exist_ok=True)
        status['dates'][dkey] = {}
        for vh in VALID_UTC:
            valid = dt.datetime(day.year, day.month, day.day, vh)
            ist = valid + IST
            hhmm = ist.strftime('%H%M')
            got = None
            for run in runs:                                   # newest published cycle first
                fh = int((valid - run).total_seconds() // 3600)
                if 0 <= fh <= MAX_FH:
                    res = get(run, fh)
                    if res:
                        got = (run, fh, res)
                        break
            for pid, p in PRODUCTS.items():
                entry = status['dates'][dkey].setdefault(pid, {})
                fname = f'{pid}_{hhmm}.png'
                title = f'{p["label"]}   VALID {hhmm} IST  {ist:%d %b %Y}'.upper()
                path = os.path.join(ddir, fname)
                if not got:
                    plot(None, None, None, p['kind'], title, 'No GFS data available for this time.', path)
                    entry[hhmm] = {'file': f'{dkey}/{fname}', 'available': False}
                    continue
                run, fh, res = got
                if res == 'synthetic':
                    field, la, lo = synthetic(p['kind'], run, fh)
                    field = field * (25 if p['kind'] == 'turb' else 1)
                    levs = []
                else:
                    flds, la, lo = res
                    field, levs = product(p['kind'], p['fls'], flds, la, lo)
                method = ('icing from GFS supercooled cloud water' if p['kind'] == 'icing'
                          else 'Ellrod turbulence index TI1 over the layer')
                lv = '/'.join(f'{q} hPa' for q in levs) or 'n/a'
                sub = f'GFS {run:%d %b %HZ} +{fh:02d}h  |  {lv}  |  {method}  |  derived guidance, not official WAFS'
                plot(field, la, lo, p['kind'], title, sub, path)
                entry[hhmm] = {'file': f'{dkey}/{fname}', 'available': True,
                               'run': run.strftime('%Y%m%d%H'), 'fh': fh, 'levels_hpa': levs}
            log(f'{dkey} {hhmm} IST: ' + (f'GFS {got[0]:%d %HZ} +{got[1]}h' if got else 'NO DATA'))

    with open(os.path.join(OUT, 'latest.json'), 'w') as f:
        json.dump(status, f, indent=1)
    write_index(status)
    shutil.rmtree(tmp, ignore_errors=True)
    log('done')


def write_index(status):
    rows = []
    for dkey, prods in status['dates'].items():
        rows.append(f'<h2>{dkey[6:]}-{dkey[4:6]}-{dkey[:4]}</h2>')
        for pid, times in prods.items():
            imgs = ''.join(f'<figure><img src="{v["file"]}" loading="lazy"><figcaption>{t} IST</figcaption></figure>'
                           for t, v in times.items())
            rows.append(f'<h3>{PRODUCTS[pid]["label"]}</h3><div class="row">{imgs}</div>')
    html = ('<!doctype html><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">'
            '<title>GFS icing / CAT charts - India</title><style>body{font-family:system-ui,sans-serif;margin:16px;background:#0b1020;color:#e6e9ef}'
            '.row{display:grid;grid-template-columns:repeat(auto-fill,minmax(260px,1fr));gap:10px}img{width:100%;background:#fff;border-radius:4px}'
            'figure{margin:0}figcaption{font-size:12px;color:#9aa4b2}h2{border-bottom:1px solid #333;padding-bottom:4px}</style>'
            f'<h1>GFS icing / CAT guidance - India</h1><p>Generated {status["generated_utc"]}. {status["note"]}.</p>'
            + ''.join(rows))
    with open(os.path.join(OUT, 'index.html'), 'w') as f:
        f.write(html)


if __name__ == '__main__':
    main()
