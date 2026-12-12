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

## Data and method

- Source: NOAA GFS 0.25° (`pgrb2` files) from the AWS open-data mirror. NOAA's global WAFS icing/GTG files are restricted, so these charts are derived from the model fields.
- **Icing:** supercooled cloud liquid water (cloud water mixing ratio × air density), only where the temperature is between 0 and −20 °C. Trace ≥ 0.01, light ≥ 0.05, moderate ≥ 0.15, severe ≥ 0.30 g/m³. Saturated rising air (RH ≥ 90 %, ω ≤ −0.1 Pa/s) with no resolved cloud water also counts as trace. FL140 uses 600 hPa and FL180 uses 500 hPa.
- **CAT:** Ellrod–Knapp index TI1 (vertical wind shear × deformation, units 10⁻⁷ s⁻²) across a ~100-hPa layer: 500–400 hPa for FL210–240 and 400–300 hPa for FL270–300. Winds are smoothed over ~1° first, close to the grid spacing the index thresholds were tuned on. Light 4–8, moderate 8–12, severe > 12.
- Grey areas: the level is below the terrain (Himalaya, Tibetan plateau); for CAT also where the layer bottom is within 40 hPa of the ground.
- **This is model-derived guidance, not official WAFS.** For flight documentation, use WAFS data from an authorised source.
- Country outlines use Natural Earth's India point-of-view boundaries.

## Run it

- Automatically every hour (at :17), from the newest GFS run available.
- Manually: Actions → *GFS icing/CAT charts* → Run workflow.
- Locally: `pip install -r requirements.txt && python make_charts.py out` (`TEST_SYNTHETIC=1` plots made-up fields without downloading).
