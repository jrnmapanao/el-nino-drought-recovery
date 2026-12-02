"""Write the observed-rainfall time-lapse page (results/Nueva_Ecija_Episode_Time_Lapse.html).

Reads results/spi3_monthly.csv, source_data/grid_cells.csv and context/noaa_oni_context.csv.
The page is one self-contained HTML file: 540 months x 188 grid cells, coloured by SPI3 state
(D <= -1, M between -1 and 0, N >= 0), with the ONI phase and episode label for each month.
SPI3 values are rounded to three decimals with numpy.round, as in the shipped page.

Usage (from episode_v3):  python make_time_lapse.py [--out PATH]
Run it after episode_analysis.py has written results/spi3_monthly.csv. It is not part of run_all.py.
"""
import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

HEAD = '<!doctype html><meta charset="utf-8"><title>Nueva Ecija observed rainfall time lapse</title><style>body{font:17px Arial;color:#203248;max-width:950px;margin:25px auto}canvas{background:#f4f7fa;border:1px solid #ccd5df}button,select,input{font:inherit;margin:8px}p{line-height:1.5}</style><h1>Observed rainfall states in Nueva Ecija</h1><p>Monthly SPI3, 1981–2025 • 188 grid cells • historical ONI context</p><button id="play">Play / pause</button><input id="slider" type="range" min="0" max="539" value="0" style="width:60%"><h2 id="label"></h2><canvas id="map" width="850" height="560"></canvas><p>Red: SPI3 ≤ −1. Gold: −1 &lt; SPI3 &lt; 0. Blue: SPI3 ≥ 0. Grey: unavailable. Grid-centre view; no interpolation. Rainfall states are not official drought declarations or impact estimates.</p><script>const D='
TAIL = ";const c=document.getElementById('map'),ctx=c.getContext('2d'),sl=document.getElementById('slider');const xs=D.cells.map(v=>v.longitude),ys=D.cells.map(v=>v.latitude),xmin=Math.min(...xs)-.05,xmax=Math.max(...xs)+.05,ymin=Math.min(...ys)-.05,ymax=Math.max(...ys)+.05;function draw(){let t=+sl.value;ctx.clearRect(0,0,850,560);D.cells.forEach((v,j)=>{let z=D.spi[t][j];ctx.fillStyle=z===null?'#aab2ba':z<=-1?'#bc4846':z<0?'#d4ad4d':'#2767b1';let x=75+(v.longitude-xmin)/(xmax-xmin)*700,y=510-(v.latitude-ymin)/(ymax-ymin)*450;ctx.fillRect(x-8,y-8,16,16)});ctx.fillStyle='#203248';ctx.font='16px Arial';ctx.fillText('Longitude '+xmin.toFixed(2)+'° to '+xmax.toFixed(2)+'°E',230,545);ctx.fillText('Latitude '+ymin.toFixed(2)+'° to '+ymax.toFixed(2)+'°N',20,25);document.getElementById('label').textContent=D.dates[t]+' | '+D.phase[t]+' '+D.events[t]}sl.oninput=draw;let timer=null;document.getElementById('play').onclick=()=>{if(timer){clearInterval(timer);timer=null}else{timer=setInterval(()=>{sl.value=(+sl.value+1)%540;draw()},250)}};draw();</script>"


def build(root):
    root = Path(root)
    spi = pd.read_csv(root / 'results/spi3_monthly.csv', index_col=0)
    grid = pd.read_csv(root / 'source_data/grid_cells.csv').sort_values('cell_id').reset_index(drop=True)
    oni = pd.read_csv(root / 'context/noaa_oni_context.csv').set_index('date').reindex(spi.index)
    assert list(spi.columns) == grid.cell_id.tolist() and len(spi) == 540
    data = {
        'dates': spi.index.tolist(),
        'spi': [[None if not np.isfinite(v) else float(r) for v, r in zip(row, np.round(row, 3))] for row in spi.to_numpy()],
        'cells': [{'cell_id': r.cell_id, 'latitude': float(r.latitude), 'longitude': float(r.longitude)} for r in grid.itertuples()],
        'phase': oni.phase.tolist(),
        'events': oni.event_id.fillna('').tolist(),
    }
    return HEAD + json.dumps(data) + TAIL


if __name__ == '__main__':
    here = Path(__file__).resolve().parent
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', type=Path, default=here / 'results' / 'Nueva_Ecija_Episode_Time_Lapse.html')
    a = ap.parse_args()
    a.out.write_text(build(here), encoding='utf-8')
    print('wrote', a.out)
