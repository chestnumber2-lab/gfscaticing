# GFS icing / CAT charts — India

Automated charts of icing and clear-air turbulence over India, rebuilt after every GFS cycle by GitHub Actions.

| Product | Levels | Times (IST) |
|---|---|---|
| Icing | FL140, FL180 | 0830, 1130, 1430, 1730 |
| CAT (GTG turbulence, EDR) | worst of FL210–240, worst of FL270–300 | 0830, 1130, 1430, 1730 |

Charts are made for today and tomorrow (IST), each from the newest GFS cycle that covers that time.

## Where the charts are

The workflow force-pushes them to the `charts` branch (one commit, so the repo doesn't grow):

- Gallery: `https://raw.githubusercontent.com/chestnumber2-lab/gfscaticing/charts/index.html` (download to view) 
- Index: `https://raw.githubusercontent.com/chestnumber2-lab/gfscaticing/charts/latest.json`
- Image: `https://raw.githubusercontent.com/chestnumber2-lab/gfscaticing/charts/YYYYMMDD/<product>_<HHMM>.png`

Products: `icing_fl140`, `icing_fl180`, `cat_fl210_240`, `cat_fl270_300`.

## Data and caveats

- Source: NOAA/NCEP GFS aviation hazard output (icing severity and GTG turbulence, 0.25°), openly published on NOMADS.
- This is GFS-only guidance from WAFC Washington's processing, **not** the official blended WAFS data set. For flight documentation, use WAFS data from an authorised source.
- Turbulence thresholds: light EDR 0.10–0.20, moderate 0.20–0.45, severe above 0.45.
- Grey areas: the flight level is below the terrain (Himalaya, Tibetan plateau).
- Country outlines use Natural Earth's India point-of-view boundaries.

## Run it

- Automatically at 0535, 1135, 1735 and 2335 UTC.
- Manually: Actions → *GFS icing/CAT charts* → Run workflow.
- Locally: `pip install -r requirements.txt && python make_charts.py out` (`TEST_SYNTHETIC=1` plots made-up fields without downloading).
