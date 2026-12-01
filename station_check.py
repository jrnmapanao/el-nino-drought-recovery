from pathlib import Path
import pandas as pd,numpy as np,json
ROOT=Path(__file__).resolve().parent.parent/'review_source/extracted/episode_v3'
if not ROOT.exists():ROOT=Path(__file__).resolve().parent/'episode_v3'
out=Path(__file__).resolve().parent/'results'
lat=15+28/60+17.29/3600;lon=120+57/60+6.89/3600
g=pd.read_csv(ROOT/'source_data/grid_cells.csv');dist=((g.latitude-lat)*111.2)**2+((g.longitude-lon)*111.2*np.cos(np.deg2rad(lat)))**2;i=dist.idxmin();c=g.loc[i]
p=pd.read_parquet(ROOT/'source_data/monthly_climate_panel.parquet');p.date=pd.to_datetime(p.date);p=p[(p.cell_id==c.cell_id)&p.date.dt.year.between(1991,2018)]
a=p.groupby(p.date.dt.month).rainfall_mm.mean().reindex(range(1,13)).to_numpy();b=np.array([6.7,24.7,22.4,32.9,208.3,184.3,341.5,386.8,239.6,180.2,91.9,28.0])
pd.DataFrame({'month':range(1,13),'pagasa_normal_mm':b,'chirps_grid_normal_mm':a,'difference_mm':a-b}).to_csv(out/'cabanatuan_normals_comparison.csv',index=False)
z=dict(station='Cabanatuan',period='1991-2018',station_lat=lat,station_lon=lon,cell_id=c.cell_id,grid_lat=c.latitude,grid_lon=c.longitude,distance_km=float(np.sqrt(dist[i])),months=len(p),pearson_r=float(np.corrcoef(a,b)[0,1]),monthly_normal_mae_mm=float(abs(a-b).mean()),monthly_normal_rmse_mm=float(np.sqrt(((a-b)**2).mean())),annual_grid_mm=float(a.sum()),annual_station_mm=float(b.sum()),annual_bias_percent=float(100*(a.sum()/b.sum()-1)),source='https://pubfiles.pagasa.dost.gov.ph/pagasaweb/files/cad/CLIMATOLOGICAL%20NORMALS%20(1991-2020)/CABANATUAN.pdf',limitation='Climatological seasonal-cycle check, not independent validation of monthly anomalies or SPI states; station inclusion in CHIRPS is unknown.')
(out/'station_summary.json').write_text(json.dumps(z,indent=2));print(json.dumps(z,indent=2))
