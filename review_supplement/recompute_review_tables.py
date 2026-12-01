from pathlib import Path
import sys,json
import numpy as np,pandas as pd
root=Path(__file__).resolve().parent.parent/'episode_v3';sys.path.insert(0,str(root.resolve()))
from episode_analysis import database,support
out=Path(__file__).resolve().parent/'recomputed';out.mkdir(exist_ok=True)
S=pd.read_csv(root/'results/states_monthly.csv',index_col=0,parse_dates=True);dates=S.index
E=pd.read_csv(root/'context/historical_enso_event_register.csv');E=E[E.phase=='El Niño'];ids=E.event_id.tolist();starts=pd.to_datetime(E.start_center_month).tolist()
C=pd.read_csv(root/'results/neutral_control_register.csv',parse_dates=['start_date'])
db,meta=database(S.values,dates,starts,ids);sup,_,_=support(db,meta,ids)
cdb,cm=database(S.values,dates,C.start_date.tolist(),C.control_id.tolist());cs,_,_=support(cdb,cm,C.control_id.tolist())
cat=pd.read_csv(root/'results/pattern_catalogue.csv');cat=cat[cat.selected].copy()
rng=np.random.default_rng(20261116);ix=rng.integers(0,13,(1000,13))
rows=[]
for p in cat.pattern:
 key=tuple(p.split('>'));v=sup[key];cv=cs.get(key,np.zeros(len(C)));n=np.array([cv[C.start_month.eq(s.month)].mean() for s in starts])
 assert np.isclose(v.mean(),cat.set_index('pattern').loc[p,'mean_episode_support'])
 q=np.quantile((v-n)[ix].mean(axis=1),[.025,.975])
 rows.append(dict(pattern=p,paired_difference_ci_low=q[0],paired_difference_ci_high=q[1]))
cat=cat.merge(pd.DataFrame(rows),on='pattern').merge(pd.read_csv(root/'results/pattern_duration_summary.csv'),on='pattern').merge(pd.read_csv(root/'results/pattern_stability.csv'),on='pattern',how='left').merge(pd.read_csv(root/'results/ordering_surrogate_check.csv')[['pattern','above_null_p975']],on='pattern')
cat.to_csv(out/'complete_selected_catalogue.csv',index=False)
T=pd.read_csv(root/'results/pattern_match_timing.csv')
rr=[]
for p,g in T.groupby('pattern'):
 a=np.array([list(map(int,s.split('>'))) for s in g.run_durations])
 for j,state in enumerate(p.split('>')):
  rr.append(dict(pattern=p,run_position=j+1,state=state,n=len(g),median=np.median(a[:,j]),q25=np.quantile(a[:,j],.25),q75=np.quantile(a[:,j],.75)))
pd.DataFrame(rr).to_csv(out/'earliest_match_run_durations.csv',index=False)
B=pd.read_csv(root/'results/cell_episode_behaviour.csv')
G=B.groupby('cell_id')[['has_drought','return_after_drought','renewed_drought']].sum()
G['return_given_drought']=G.return_after_drought/G.has_drought
G['relapse_given_return']=G.renewed_drought/G.return_after_drought.replace(0,np.nan)
G.to_csv(out/'conditional_cell_rates.csv')
coverage=C.groupby('start_month').size().to_dict()
oni=pd.read_csv(root/'context/noaa_oni_context.csv',parse_dates=['date']).set_index('date')
phase=[];control_dates=set(d for start in C.start_date for d in pd.date_range(start,periods=13,freq='MS'))
for e in E.itertuples():
 z=oni.loc[e.start_center_month:pd.Timestamp(e.start_center_month)+pd.DateOffset(months=12)]
 phase.append(dict(episode_id=e.event_id,neutral_months=sum(z.phase=='Neutral'),la_nina_months=sum(z.phase=='La Niña'),months_overlapping_control_windows=sum(d in control_dates for d in z.index)))
pd.DataFrame(phase).to_csv(out/'fixed_window_phase_audit.csv',index=False)
mins={p.stem:int(pd.read_csv(p)['n'].min()) for p in (root/'results').glob('calibration_exclude_*.csv')}
summary=dict(coverage={int(k):int(v) for k,v in coverage.items()},min_fold_reference=min(mins.values()),return_range=[G.return_given_drought.min()*100,G.return_given_drought.max()*100],relapse_range=[G.relapse_given_return.min()*100,G.relapse_given_return.max()*100],windows_with_lanina=sum(r['la_nina_months']>0 for r in phase))
(out/'review_summary.json').write_text(json.dumps(summary,indent=2))
for name in ['actual_episode_summary.csv','pattern_match_timing.csv','state_run_durations.csv','pattern_episode_support.csv','neutral_control_register.csv','fold_audit.csv','spatial_block_support.csv','sensitivity_patterns.csv']:
 import shutil;shutil.copy(root/'results'/name,out/name)
print(json.dumps(summary,indent=2))
print(cat[cat.pattern.isin(['M>D>M','D>M>N','M>D>M>N'])][['pattern','median_duration_months','q25_duration','q75_duration','paired_difference_ci_low','paired_difference_ci_high']].to_string(index=False))
print(pd.DataFrame(rr).query("pattern == 'M>D>M' or pattern == 'D>M>N'").to_string(index=False))
