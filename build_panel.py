"""Rebuild the analysis rainfall extract from CHIRPS v3 monthly NetCDF files.

Input
  --chirps-dir   folder holding chirps-v3.0.<YEAR>.monthly.nc for 1981-2025
  --boundary     geoBoundaries PHL ADM2 GeoJSON (full file or the clipped
                 episode_v3/source_data/nueva_ecija_boundary.geojson)

Rules (the same ones that reproduce the shipped grid)
  1. A CHIRPS grid cell belongs to the province when its centre falls inside
     the province polygon (even-odd rule, holes excluded).
  2. Cells are numbered NE_0001, NE_0002, ... in row-major order: latitude
     ascending, then longitude ascending.
  3. Rainfall is the monthly total in mm, copied from the file as float32
     with no rescaling or rounding. Any missing value in a selected cell
     stops the build.
  4. Dates are the first day of each month. Rows are sorted by cell, then date.

Output (default folder: build_out/)
  monthly_climate_panel_rebuilt.parquet   date, cell_id, rainfall_mm, latitude, longitude
  grid_cells_rebuilt.csv                  cell_id, latitude, longitude
  build_provenance.json                   inputs, hashes, package versions

The analysis pipeline reads only date, cell_id and rainfall_mm from the panel.

Usage
  python build_panel.py --chirps-dir /data/chirps --boundary /data/geoBoundaries-PHL-ADM2.geojson \
      --verify-inputs --compare

--compare checks the rebuilt panel and grid against the shipped files in
episode_v3/source_data and exits with status 1 on any difference.
"""
import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import xarray as xr
from matplotlib.path import Path as MPath

HERE = Path(__file__).resolve().parent
SRC = HERE / 'episode_v3' / 'source_data'
YEARS = range(1981, 2026)
RES = 0.05


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 22), b''):
            h.update(chunk)
    return h.hexdigest()


def load_revisions(path=None):
    """Documented later copies of source files (chirps_revisions.csv), or an empty table."""
    path = Path(path) if path else SRC / 'chirps_revisions.csv'
    return pd.read_csv(path, dtype=str) if path.exists() else pd.DataFrame(
        columns=['file_name', 'bytes', 'sha256', 'affected_months', 'note'])


def verify_inputs(chirps_dir, boundary, manifest):
    """Compare each input with input_manifest.csv. Missing files are errors for CHIRPS.
    A file that matches a documented revision instead of the manifest copy is accepted and reported."""
    m = pd.read_csv(manifest).set_index('file_name')
    rev = load_revisions()
    problems = []
    for y in YEARS:
        name = f'chirps-v3.0.{y}.monthly.nc'
        p = chirps_dir / name
        if not p.exists():
            problems.append(f'missing {name}')
        elif name not in m.index:
            problems.append(f'{name} not listed in manifest')
        elif sha256(p) != m.loc[name, 'sha256']:
            if sha256(p) in set(rev.loc[rev.file_name == name, 'sha256']):
                print(f'note: {name} is a documented later copy, not the manifest copy (see chirps_revisions.csv)')
            else:
                problems.append(f'checksum mismatch {name}')
    b = Path(boundary)
    if b.name in m.index:
        if sha256(b) != m.loc[b.name, 'sha256']:
            problems.append(f'checksum mismatch {b.name} (a different geoBoundaries build?)')
    else:
        print(f'note: {b.name} is not in the manifest (a clipped file?); boundary hash not checked')
    return problems


def province_polygon(boundary, name):
    gj = json.load(open(boundary))
    feats = gj['features']
    if len(feats) > 1:
        feats = [f for f in feats if f['properties'].get('shapeName') == name]
        if len(feats) != 1:
            raise SystemExit(f'expected exactly one feature named {name!r}, found {len(feats)}')
    geom = feats[0]['geometry']
    polys = geom['coordinates'] if geom['type'] == 'MultiPolygon' else [geom['coordinates']]
    return polys


def inside(points, polys):
    """Even-odd test: inside an outer ring and outside every hole."""
    out = np.zeros(len(points), bool)
    for rings in polys:
        hit = MPath(np.asarray(rings[0])).contains_points(points)
        for hole in rings[1:]:
            hit &= ~MPath(np.asarray(hole)).contains_points(points)
        out |= hit
    return out


def pick_axes(da):
    lat = next((d for d in da.dims if d.lower().startswith('lat')), None)
    lon = next((d for d in da.dims if d.lower().startswith('lon')), None)
    tim = next((d for d in da.dims if d.lower() == 'time' or d.lower().startswith('t')), None)
    if not (lat and lon and tim):
        raise SystemExit(f'cannot identify time/lat/lon in dims {da.dims}')
    return tim, lat, lon


def pick_var(ds, override):
    if override:
        return ds[override]
    cands = [v for v in ds.data_vars if len(ds[v].dims) == 3]
    if 'precip' in cands:
        return ds['precip']
    if len(cands) == 1:
        return ds[cands[0]]
    raise SystemExit(f'choose the rainfall variable with --var; candidates: {cands}')


def select_cells(lat, lon, polys, prefix):
    lat = np.asarray(lat, 'float32')
    lon = np.asarray(lon, 'float32')
    allx = np.array([c for rings in polys for ring in rings for c in ring])
    x0, y0 = allx.min(0) - RES
    x1, y1 = allx.max(0) + RES
    ilat = np.where((lat >= y0) & (lat <= y1))[0]
    ilon = np.where((lon >= x0) & (lon <= x1))[0]
    LA, LO = np.meshgrid(lat[ilat].astype('float64'), lon[ilon].astype('float64'), indexing='ij')
    pts = np.c_[LO.ravel(), LA.ravel()]
    keep = inside(pts, polys)
    ii, jj = np.meshgrid(ilat, ilon, indexing='ij')
    ii, jj = ii.ravel()[keep], jj.ravel()[keep]
    order = np.lexsort((lon[jj], lat[ii]))  # latitude ascending, then longitude ascending
    ii, jj = ii[order], jj[order]
    ids = [f'{prefix}_{k + 1:04d}' for k in range(len(ii))]
    return ids, ii, jj, lat, lon


def build(chirps_dir, boundary, name, prefix, var):
    polys = province_polygon(boundary, name)
    ids = ii = jj = lat0 = lon0 = None
    frames = []
    for y in YEARS:
        p = chirps_dir / f'chirps-v3.0.{y}.monthly.nc'
        if not p.exists():
            raise SystemExit(f'missing {p.name}')
        with xr.open_dataset(p, mask_and_scale=True) as ds:
            da = pick_var(ds, var)
            tdim, ydim, xdim = pick_axes(da)
            units = str(da.attrs.get('units', ''))
            if 'mm' not in units.lower():
                raise SystemExit(f'{p.name}: unexpected units {units!r}; expected mm per month')
            lat = ds[ydim].values.astype('float32')
            lon = ds[xdim].values.astype('float32')
            if ids is None:
                ids, ii, jj, lat0, lon0 = select_cells(lat, lon, polys, prefix)
                print(f'selected {len(ids)} cells')
            elif not (np.array_equal(lat, lat0) and np.array_equal(lon, lon0)):
                raise SystemExit(f'{p.name}: grid differs from the first file')
            da = da.transpose(tdim, ydim, xdim)
            sub = da.isel({ydim: slice(int(ii.min()), int(ii.max()) + 1),
                           xdim: slice(int(jj.min()), int(jj.max()) + 1)}).values
            vals = sub[:, ii - ii.min(), jj - jj.min()].astype('float32')
            vals[vals < 0] = np.nan  # CHIRPS fill values such as -9999
            t = pd.DatetimeIndex(pd.to_datetime(ds[tdim].values))
        months = t.to_period('M').to_timestamp()
        if len(months) != 12 or set(months.year) != {y} or months.month.tolist() != list(range(1, 13)):
            raise SystemExit(f'{p.name}: expected the 12 months of {y}, found {list(months)}')
        if np.isnan(vals).any():
            bad = np.argwhere(np.isnan(vals))[0]
            raise SystemExit(f'{p.name}: missing value in {ids[bad[1]]} for {months[bad[0]].date()}')
        n = len(ids)
        frames.append(pd.DataFrame({
            'date': np.tile(months.values, n),
            'cell_id': np.repeat(ids, 12),
            'rainfall_mm': vals.T.reshape(-1),
            'latitude': np.repeat(lat0[ii], 12),
            'longitude': np.repeat(lon0[jj], 12)}))
        print(f'read {p.name}', flush=True)
    df = pd.concat(frames, ignore_index=True)
    df['date'] = pd.to_datetime(df['date']).astype('datetime64[ns]')
    df = df.sort_values(['cell_id', 'date'], kind='stable').reset_index(drop=True)
    df['rainfall_mm'] = df['rainfall_mm'].astype('float32')
    df['latitude'] = df['latitude'].astype('float32')
    df['longitude'] = df['longitude'].astype('float32')
    grid = df.drop_duplicates('cell_id')[['cell_id', 'latitude', 'longitude']].reset_index(drop=True)
    return df, grid


def compare(df, grid, shipped_panel, shipped_grid, known_months=()):
    """known_months: 'YYYY-MM' strings where a documented source revision explains differences."""
    ok = True
    sp = pd.read_parquet(shipped_panel)[['date', 'cell_id', 'rainfall_mm', 'latitude', 'longitude']]
    sp['date'] = pd.to_datetime(sp['date'])
    sg = pd.read_csv(shipped_grid)
    if len(df) != len(sp):
        print(f'FAIL row count: rebuilt {len(df)}, shipped {len(sp)}')
        return False
    sp = sp.sort_values(['cell_id', 'date']).reset_index(drop=True)
    for c in ['date', 'cell_id']:
        same = (df[c].to_numpy() == sp[c].to_numpy()).all()
        print(f'{"PASS" if same else "FAIL"} {c} identical')
        ok &= bool(same)
    x, y = df['rainfall_mm'].to_numpy(), sp['rainfall_mm'].to_numpy()
    same = np.array_equal(x, y)
    if same:
        print('PASS rainfall_mm identical (float32)')
    else:
        d = np.abs(x.astype('float64') - y.astype('float64'))
        bad = d > 0
        months = sorted(set(df['date'].to_numpy()[bad].astype('datetime64[M]').astype(str)))
        print(f'  differing values {int(bad.sum())}, max abs difference {d.max():.6g} mm, months {", ".join(months)}')
        explained = bool(known_months) and set(months) <= set(known_months)
        if explained:
            print('PASS rainfall_mm identical (float32) except in months covered by a documented source revision')
            print('  (see episode_v3/source_data/chirps_revisions.csv)')
        else:
            print('FAIL rainfall_mm identical (float32)')
        same = explained
    ok &= same
    for c in ['latitude', 'longitude']:
        same = np.array_equal(df[c].to_numpy(), sp[c].to_numpy())
        print(f'{"PASS" if same else "FAIL"} {c} identical (float32)')
        ok &= same
    same = (grid.cell_id.tolist() == sg.cell_id.tolist()
            and np.array_equal(grid.latitude.to_numpy(), sg.latitude.to_numpy().astype('float32'))
            and np.array_equal(grid.longitude.to_numpy(), sg.longitude.to_numpy().astype('float32')))
    print(f'{"PASS" if same else "FAIL"} grid_cells.csv matches')
    return bool(ok & same)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--chirps-dir', required=True, type=Path)
    ap.add_argument('--boundary', required=True, type=Path)
    ap.add_argument('--province', default='Nueva Ecija')
    ap.add_argument('--prefix', default='NE')
    ap.add_argument('--var', default=None, help='NetCDF rainfall variable (default: precip, else the only 3-D variable)')
    ap.add_argument('--out', type=Path, default=HERE / 'build_out')
    ap.add_argument('--verify-inputs', action='store_true', help='check SHA256 hashes against input_manifest.csv')
    ap.add_argument('--compare', action='store_true', help='compare with the shipped panel and grid')
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    if a.verify_inputs:
        problems = verify_inputs(a.chirps_dir, a.boundary, SRC / 'input_manifest.csv')
        if problems:
            print('input verification FAILED:\n  ' + '\n  '.join(problems))
            sys.exit(2)
        print('input verification passed')
    df, grid = build(a.chirps_dir, a.boundary, a.province, a.prefix, a.var)
    hashes = {f'chirps-v3.0.{y}.monthly.nc': sha256(a.chirps_dir / f'chirps-v3.0.{y}.monthly.nc') for y in YEARS}
    rev = load_revisions()
    used = rev[[hashes.get(n) == h for n, h in zip(rev.file_name, rev.sha256)]]
    known_months = sorted({mo for cell in used.affected_months for mo in str(cell).split(';') if mo})
    df.to_parquet(a.out / 'monthly_climate_panel_rebuilt.parquet', index=False)
    grid.to_csv(a.out / 'grid_cells_rebuilt.csv', index=False)
    json.dump({'rows': len(df), 'cells': int(grid.shape[0]), 'months': int(df.date.nunique()),
               'chirps_files': hashes, 'documented_revisions_used': used.file_name.tolist(),
               'boundary_file': a.boundary.name, 'boundary_sha256': sha256(a.boundary),
               'versions': {'numpy': np.__version__, 'pandas': pd.__version__, 'xarray': xr.__version__}},
              open(a.out / 'build_provenance.json', 'w'), indent=2)
    print(f'wrote {a.out}: {len(df)} rows, {grid.shape[0]} cells')
    if a.compare:
        if not compare(df, grid, SRC / 'monthly_climate_panel.parquet', SRC / 'grid_cells.csv', known_months):
            sys.exit(1)
        print('rebuilt panel matches the shipped extract')


if __name__ == '__main__':
    main()
