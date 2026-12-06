#!/usr/bin/env python3
"""
GFS aviation hazard charts for India.

Products (each at 0830 / 1130 / 1430 / 1730 IST = 03 / 06 / 09 / 12 UTC):
  icing_fl140     icing severity at FL140
  icing_fl180     icing severity at FL180
  cat_fl210_240   worst GTG turbulence (EDR) between FL210 and FL240
  cat_fl270_300   worst GTG turbulence (EDR) between FL270 and FL300

Data: NOAA/NCEP GFS aviation hazard output (icing severity + GTG turbulence,
0.25 deg), published openly on NOMADS. This is GFS-only guidance from WAFC
Washington's processing, NOT the official blended WAFS data set.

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
MAX_FH = 48                                   # hazard output stops at T+48
NOMADS = 'https://nomads.ncep.noaa.gov/pub/data/nccf/com'
AWS = 'https://noaa-gfs-bdp-pds.s3.amazonaws.com'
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


# ───────────────────────────────────────────────────────────── discovery
_listing_cache = {}


def listing(url):
    """Return the hrefs of an HTTP directory listing (cached)."""
    if url in _listing_cache:
        return _listing_cache[url]
    try:
        r = requests.get(url, headers=UA, timeout=60)
        hrefs = re.findall(r'href="([^"?]+)"', r.text) if r.ok else []
    except requests.RequestException:
        hrefs = []
    hrefs = [urllib.parse.unquote(h.split('/')[-2] + '/' if h.endswith('/') else h.split('/')[-1]) for h in hrefs]
    _listing_cache[url] = hrefs
    return hrefs


def hazard_files(run):
    """Map forecast hour -> URL of the hazard GRIB2 for one GFS cycle.

    Searches the GFS atmos folder and the separate WAFS package folder on
    NOMADS, preferring blended > unblended > GFS-native files.
    """
    d, hh = run.strftime('%Y%m%d'), run.strftime('%H')
    found = {}   # fh -> (rank, url)

    def consider(url, name):
        if not name.endswith('.grib2') or not re.search(r'wafs', name, re.I) or '0p25' not in name:
            return
        if re.search(r'grb45|nouswafs|1p25', name, re.I):
            return
        m = re.search(r'f(\d{2,3})\.grib2$', name)
        if not m:
            return
        fh = int(m.group(1))
        rank = 0 if 'blended' in name.lower() and 'unblended' not in name.lower() else (1 if 'unblended' in name.lower() else 2)
        if fh not in found or rank < found[fh][0]:
            found[fh] = (rank, url)

    # 1. GFS atmos folder (gfs.tHHz.wafs_0p25.fFFF.grib2)
    base = f'{NOMADS}/gfs/prod/gfs.{d}/{hh}/atmos/'
    for name in listing(base):
        consider(base + name, name)

    # 2. separate WAFS package (wafs.YYYYMMDD/HH/...): crawl a few levels deep
    def crawl(url, depth):
        for name in listing(url):
            if name.endswith('/'):
                if depth > 0 and not name.startswith('..'):
                    crawl(url + name, depth - 1)
            else:
                consider(url + name, name)
    wroot = f'{NOMADS}/wafs/prod/'
    for name in listing(wroot):
        if name.rstrip('/') == f'wafs.{d}':
            crawl(f'{wroot}wafs.{d}/{hh}/', 3)

    # 3. AWS open-data mirror of GFS, if NOMADS listing came back empty
    if not found:
        for fh in range(0, MAX_FH + 1, 3):
            found[fh] = (3, f'{AWS}/gfs.{d}/{hh}/atmos/gfs.t{hh}z.wafs_0p25.f{fh:03d}.grib2')
    return {fh: u for fh, (r, u) in found.items()}


# ───────────────────────────────────────────────────────────── download
HAZARD_VAR = re.compile(r'ICE|ICSEV|EDP|EDR|TURB|GTG|CAT', re.I)


def download(url, dest):
    """Fetch only the icing/turbulence messages via the .idx file when possible."""
    try:
        idx = requests.get(url + '.idx', headers=UA, timeout=60)
        if idx.ok and idx.text.strip():
            lines = [l.split(':') for l in idx.text.strip().splitlines()]
            starts = [int(l[1]) for l in lines]
            want = [i for i, l in enumerate(lines) if len(l) > 3 and HAZARD_VAR.search(l[3])]
            if want:
                with open(dest, 'wb') as f:
                    for i in want:
                        end = starts[i + 1] - 1 if i + 1 < len(starts) else ''
                        r = requests.get(url, headers={**UA, 'Range': f'bytes={starts[i]}-{end}'}, timeout=120)
                        if r.status_code not in (200, 206):
                            raise IOError(f'range {r.status_code}')
                        f.write(r.content)
                log(f'    idx: {len(want)} of {len(lines)} messages')
                return True
    except (requests.RequestException, IOError, ValueError) as e:
        log('    idx path failed:', e)
    try:
        with requests.get(url, headers=UA, timeout=300, stream=True) as r:
            if not r.ok:
                return False
            with open(dest, 'wb') as f:
                for chunk in r.iter_content(1 << 20):
                    f.write(chunk)
        return True
    except requests.RequestException as e:
        log('    download failed:', e)
        return False


# ───────────────────────────────────────────────────────────── decode
_inventory_logged = False


def read_fields(path):
    """Return {'icing': {hPa: (data, lats, lons, name)}, 'turb': {...}} for the India box."""
    import pygrib
    global _inventory_logged
    out = {'icing': {}, 'turb': {}}
    grbs = pygrib.open(path)
    for m in grbs:
        name = getattr(m, 'name', '')
        cat = m['parameterCategory'] if m.valid_key('parameterCategory') else None
        num = m['parameterNumber'] if m.valid_key('parameterNumber') else None
        tol = m.typeOfLevel
        if not _inventory_logged:
            log(f'      {m.shortName:10s} cat={cat} num={num} {tol}={m.level}  {name}')
        if tol == 'isobaricInPa':
            hpa = m.level / 100.0
        elif tol == 'isobaricInhPa':
            hpa = float(m.level)
            if m.valid_key('scaledValueOfFirstFixedSurface') and m.valid_key('scaleFactorOfFirstFixedSurface'):
                hpa = m['scaledValueOfFirstFixedSurface'] / 10 ** m['scaleFactorOfFirstFixedSurface'] / 100.0
        else:
            continue
        lname = name.lower()
        if 'icing' in lname or (cat == 19 and num in (37, 234)):
            kind = 'icing'
        elif 'eddy dissipation' in lname or 'turbulence' in lname or (cat == 19 and num in (28, 29, 30)):
            kind = 'turb'
        else:
            continue
        data, lats, lons = m.data(lat1=S, lat2=N, lon1=W, lon2=E)
        prev = out[kind].get(round(hpa, 1))
        # if both mean and max turbulence exist at one level, keep the max
        if prev is not None and kind == 'turb' and 'max' not in lname:
            continue
        out[kind][round(hpa, 1)] = (np.ma.masked_invalid(np.ma.asarray(data, dtype=float)), lats, lons, name)
    grbs.close()
    _inventory_logged = True
    return out


def pick_levels(levels, fls, tol=6.0):
    """Levels (hPa) in the file closest to each FL, within tol hPa."""
    chosen = []
    for fl in fls:
        target = fl_to_hpa(fl)
        best = min(levels, key=lambda p: abs(p - target), default=None)
        if best is not None and abs(best - target) <= tol and best not in chosen:
            chosen.append(best)
    return chosen


def hpa_to_fl(p):
    return min(range(50, 460, 10), key=lambda fl: abs(fl_to_hpa(fl) - p))


# ───────────────────────────────────────────────────────────── plotting
ICE_BOUNDS = [0.5, 1.5, 2.5, 3.5, 10]
ICE_COLORS = ['#a6d8ff', '#3a8ee6', '#ff9f1c', '#d62828']
ICE_LABELS = ['Trace', 'Light', 'Moderate', 'Severe']
TURB_BOUNDS = [0.10, 0.20, 0.45, 5]
TURB_COLORS = ['#ffe066', '#ff9f1c', '#d62828']
TURB_LABELS = ['Light (EDR 0.10-0.20)', 'Moderate (0.20-0.45)', 'Severe (>0.45)']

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
    runs = recent_runs(now)
    status = {'generated_utc': now.strftime('%Y-%m-%dT%H:%MZ'), 'domain': [W, E, S, N],
              'note': 'NOAA GFS icing severity / GTG turbulence (WAFC Washington processing) - guidance, not official blended WAFS',
              'dates': {}}

    tmp = tempfile.mkdtemp()
    file_index = {}      # run -> {fh: url}
    decoded = {}         # (run, fh) -> fields or None

    def fields_for(run, fh):
        key = (run, fh)
        if key in decoded:
            return decoded[key]
        if SYNTH:
            decoded[key] = 'synthetic'
            return decoded[key]
        if run not in file_index:
            file_index[run] = hazard_files(run)
            log(f'  run {run:%Y%m%d %HZ}: {len(file_index[run])} hazard files listed')
        url = file_index[run].get(fh)
        decoded[key] = None
        if url:
            dest = os.path.join(tmp, f'{run:%Y%m%d%H}_f{fh:03d}.grib2')
            log(f'  fetching {url}')
            if download(url, dest):
                try:
                    flds = read_fields(dest)
                    if flds['icing'] or flds['turb']:
                        decoded[key] = (flds, url)
                        log(f'    icing levels {sorted(flds["icing"])}  turb levels {sorted(flds["turb"])}')
                except Exception as e:
                    log('    decode failed:', e)
                os.remove(dest)
        return decoded[key]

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
            for run in runs:                                   # newest usable cycle first
                fh = int((valid - run).total_seconds() // 3600)
                if fh < 0 or fh > MAX_FH:
                    continue
                if not SYNTH and fh not in hazard_files_cached(file_index, run):
                    continue
                res = fields_for(run, fh)
                if res:
                    got = (run, fh, res)
                    break
            for pid, p in PRODUCTS.items():
                entry = status['dates'][dkey].setdefault(pid, {})
                fname = f'{pid}_{hhmm}.png'
                title = f'{p["label"]}   VALID {hhmm} IST  {ist:%d %b %Y}'.upper()
                if not got:
                    plot(None, None, None, p['kind'], title, 'No GFS hazard data available for this time.', os.path.join(ddir, fname))
                    entry[hhmm] = {'file': f'{dkey}/{fname}', 'available': False}
                    continue
                run, fh, res = got
                if res == 'synthetic':
                    field, la, lo = synthetic(p['kind'], run, fh)
                    used = p['fls'][-1:]
                else:
                    flds, url = res
                    levels = flds[p['kind']]
                    chosen = pick_levels(list(levels), p['fls'])
                    if chosen:
                        stack = [levels[c][0] for c in chosen]
                        field = stack[0] if len(stack) == 1 else np.ma.max(np.ma.stack(stack), axis=0)
                        la, lo = levels[chosen[0]][1], levels[chosen[0]][2]
                        if p['kind'] == 'turb' and np.ma.max(field) > 2:   # EDR x 100 scaling
                            field = np.where(field >= 0, field / 100.0, field)
                        used = sorted(hpa_to_fl(c) for c in chosen)
                    else:
                        field, la, lo, used = None, None, None, []
                lv = ('FL' + '/'.join(str(u) for u in used)) if used else 'n/a'
                sub = (f'GFS {run:%d %b %HZ} +{fh:02d}h  |  levels used: {lv}  |  '
                       f'NOAA GFS {"icing severity" if p["kind"] == "icing" else "GTG turbulence (EDR)"} - guidance, not official WAFS')
                plot(field, la, lo, p['kind'], title, sub, os.path.join(ddir, fname))
                entry[hhmm] = {'file': f'{dkey}/{fname}', 'available': field is not None,
                               'run': run.strftime('%Y%m%d%H'), 'fh': fh, 'levels': used}
            log(f'{dkey} {hhmm} IST: ' + (f'GFS {got[0]:%d %HZ} +{got[1]}h' if got else 'NO DATA'))

    with open(os.path.join(OUT, 'latest.json'), 'w') as f:
        json.dump(status, f, indent=1)
    write_index(status)
    shutil.rmtree(tmp, ignore_errors=True)
    log('done')


def hazard_files_cached(file_index, run):
    if run not in file_index:
        file_index[run] = hazard_files(run)
        log(f'  run {run:%Y%m%d %HZ}: {len(file_index[run])} hazard files listed')
    return file_index[run]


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
