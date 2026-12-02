"""Sensitivity of the focal patterns to the SPI timescale and to the M/N boundary.

The primary analysis uses SPI3 with D <= -1, -1 < M < 0 and N >= 0. This script reruns the
episode-centred mining with
  * the SPI timescale set to 1, 3 (reproduces the primary analysis) and 6 months, and
  * the M/N boundary moved to -0.5 or +0.5 (D stays at SPI <= -1), using SPI3.
Calibration (gamma fit per cell and calendar month, zero-rainfall mass, reference 1991-2020),
the 13-month windows, the mining rules, the support threshold and the calendar-matched
neutral controls are the same as in episode_analysis.py. Nothing in results/ is overwritten.

Usage (from episode_v3):  python sensitivity_spi_boundary.py
Output: results/sensitivity_spi_boundary.csv and results/sensitivity_spi_boundary_selected.csv
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import gamma, norm
sys.path.insert(0, str(Path(__file__).resolve().parent))
from episode_analysis import database, support, selected

FOCAL = ['M>D', 'D>M', 'M>D>M', 'N>M>D', 'D>M>N']


def spi_k(R, dates, ref, k):
    """Same estimator as episode_analysis.calibrate, with a k-month accumulation window."""
    sums = pd.DataFrame(R).rolling(k).sum().to_numpy()
    valid = pd.Series(ref).rolling(k).sum().eq(k).to_numpy()
    spi = np.full_like(R, np.nan)
    for j in range(R.shape[1]):
        for m in range(1, 13):
            target = dates.month == m
            x = sums[target & valid, j]
            x = x[np.isfinite(x)]
            pos = x[x > 0]
            if len(x) >= 20 and len(pos) >= 10 and np.std(pos) > 1e-10:
                try:
                    a, _, scale = gamma.fit(pos, floc=0)
                    q = np.mean(x == 0)
                    spi[target, j] = norm.ppf(np.clip(q + (1 - q) * gamma.cdf(sums[target, j], a, scale=scale), 1e-6, 1 - 1e-6))
                except (ValueError, RuntimeError):
                    pass
    return spi


def states_b(a, boundary):
    return np.where(~np.isfinite(a), '?', np.where(a <= -1, 'D', np.where(a < boundary, 'M', 'N')))


def load(root):
    root = Path(root)
    panel = pd.read_parquet(root / 'source_data/monthly_climate_panel.parquet')
    panel.date = pd.to_datetime(panel.date)
    grid = pd.read_csv(root / 'source_data/grid_cells.csv').sort_values('cell_id').reset_index(drop=True)
    dates = pd.DatetimeIndex(sorted(panel.date.unique()))
    R = panel.pivot(index='date', columns='cell_id', values='rainfall_mm').reindex(index=dates, columns=grid.cell_id).to_numpy()
    events = pd.read_csv(root / 'context/historical_enso_event_register.csv')
    ens = events[events.phase == 'El Niño']
    oni = pd.read_csv(root / 'context/noaa_oni_context.csv', parse_dates=['date']).set_index('date').reindex(dates)
    return dates, R, ens.event_id.tolist(), pd.to_datetime(ens.start_center_month).tolist(), oni


def evaluate(S, dates, ids, starts, oni, label):
    db, meta = database(S, dates, starts, ids)
    sup, _, den = support(db, meta, ids)
    neutral = oni.phase.eq('Neutral').to_numpy()
    controls = [i for i in range(len(dates) - 12) if neutral[i:i + 13].all() and dates[i].month in {s.month for s in starts}]
    cids = [dates[i].strftime('NEUTRAL_%Y%m') for i in controls]
    cdb, cm = database(S, dates, [dates[i] for i in controls], cids)
    cs, _, _ = support(cdb, cm, cids)
    rows = []
    for p in sorted(sup):
        v = sup[p]
        cv = cs.get(p, np.zeros(len(cids)))
        matched = np.array([np.mean(cv[[k for k, i in enumerate(controls) if dates[i].month == st.month]])
                            if any(dates[i].month == st.month for i in controls) else np.nan for st in starts])
        ok = np.isfinite(matched)
        rows.append(dict(variant=label, pattern='>'.join(p), mean_episode_support=np.mean(v), episodes_ge10=int(np.sum(v >= .1)),
                         selected=selected(v), matched_neutral_support=np.mean(matched[ok]) if ok.any() else np.nan,
                         support_difference=np.mean(v[ok]) - np.mean(matched[ok]) if ok.any() else np.nan,
                         episodes_above_matched_neutral=int(np.sum(v[ok] > matched[ok])), matched_episodes=int(ok.sum()),
                         cell_episode_sequences=len(db), neutral_windows=len(controls)))
    return pd.DataFrame(rows)


def main(root):
    root = Path(root)
    dates, R, ids, starts, oni = load(root)
    ref = (dates.year >= 1991) & (dates.year <= 2020)
    spi = {k: spi_k(R, dates, ref, k) for k in (1, 3, 6)}
    variants = [('SPI1, M/N at 0', 1, 0.0), ('SPI3, M/N at 0 (primary)', 3, 0.0), ('SPI6, M/N at 0', 6, 0.0),
                ('SPI3, M/N at -0.5', 3, -0.5), ('SPI3, M/N at +0.5', 3, 0.5)]
    out = []
    for label, k, b in variants:
        S = states_b(spi[k], b)
        df = evaluate(S, dates, ids, starts, oni, label)
        df['spi_scale'], df['mn_boundary'] = k, b
        df['share_D'] = float(np.mean(S[S != '?'] == 'D'))
        df['share_M'] = float(np.mean(S[S != '?'] == 'M'))
        df['share_N'] = float(np.mean(S[S != '?'] == 'N'))
        out.append(df)
        print(label, 'sequences', df.cell_episode_sequences.iloc[0], 'selected', int(df.selected.sum()), flush=True)
    full = pd.concat(out, ignore_index=True)
    res = root / 'results'
    full[full.selected | full.pattern.isin(FOCAL)].to_csv(res / 'sensitivity_spi_boundary_selected.csv', index=False)
    full[full.pattern.isin(FOCAL)].to_csv(res / 'sensitivity_spi_boundary.csv', index=False)
    return full


if __name__ == '__main__':
    main(Path(__file__).resolve().parent)
