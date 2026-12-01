from pathlib import Path
import sys,json,itertools
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent.parent/'review_source/extracted/episode_v3'
if not ROOT.exists(): ROOT=Path(__file__).resolve().parent/'episode_v3'
sys.path.insert(0,str(ROOT))
from episode_analysis import runs,calibrate,states
OUT=Path(__file__).resolve().parent/'results';OUT.mkdir(exist_ok=True)
sf=pd.read_csv(ROOT/'results/states_monthly.csv',index_col=0);dates=pd.to_datetime(sf.index);S=sf.to_numpy();cells=sf.columns
E=pd.read_csv(ROOT/'context/historical_enso_event_register.csv');E=E[E.phase=='El Niño'];starts=[dates.get_loc(pd.Timestamp(x)) for x in E.start_center_month]
oni=pd.read_csv(ROOT/'context/noaa_oni_context.csv',parse_dates=['date']).set_index('date').reindex(dates);neutral=oni.phase.eq('Neutral').to_numpy()
P=[p for L in [2,3,4] for p in itertools.product('DMN',repeat=L) if all(a!=b for a,b in zip(p,p[1:]))];pi={p:i for i,p in enumerate(P)}
def supports(arr,starts,L=13,minrun=1,uncensored=False):
 out=np.zeros((len(starts),len(P)))
 for e,i in enumerate(starts):
  for j in range(arr.shape[1]):
   rr=runs(arr[i:i+L,j]);hits=set()
   for k in range(len(rr)):
    for n in [2,3,4]:
     sub=rr[k:k+n]
     if len(sub)!=n:continue
     if any(v=='?' for v,a,b in sub):continue
     if minrun>1 and any(b-a+1<minrun for v,a,b in sub if v in 'DN'):continue
     if uncensored and (sub[0][1]==0 or sub[-1][2]==L-1):continue
     hits.add(pi[tuple(v for v,a,b in sub)])
   for p in hits:out[e,p]+=1/arr.shape[1]
 return out
obs=supports(S,starts);selected=(obs.mean(0)>=.1)&((obs>=.1).sum(0)>=3)
rows=[]
for L in [9,13,18]:
 for rule in ['standard','neutral_lookback2','nonoverlap']:
  controls=[i for i in range(2,len(dates)-L+1) if neutral[i:i+L].all() and dates[i].month in {dates[t].month for t in starts} and (rule!='neutral_lookback2' or neutral[i-2:i].all())]
  if rule=='nonoverlap':
   keep=[]
   for i in controls:
    if not keep or i>=keep[-1]+L:keep.append(i)
   controls=keep
  warm=supports(S,starts,L);cs=supports(S,controls,L)
  covered=[e for e,i in enumerate(starts) if any(dates[c].month==dates[i].month for c in controls)]
  matched=np.array([cs[[k for k,c in enumerate(controls) if dates[c].month==dates[starts[e]].month]].mean(0) for e in covered])
  for p,ix in pi.items():
   rows.append(dict(window=L,control_rule=rule,pattern='>'.join(p),controls=len(controls),matched_episodes=len(covered),warm_support=warm[covered,ix].mean() if covered else np.nan,neutral_support=matched[:,ix].mean() if covered else np.nan,difference=(warm[covered,ix]-matched[:,ix]).mean() if covered else np.nan,selected=bool(warm[:,ix].mean()>=.1 and (warm[:,ix]>=.1).sum()>=3)))
pd.DataFrame(rows).to_csv(OUT/'window_control_sensitivity.csv',index=False)
rows=[]
for name,m,u in [('primary',1,False),('D_N_min2',2,False),('fully_observed_matches',1,True),('D_N_min2_fully_observed',2,True)]:
 v=supports(S,starts,minrun=m,uncensored=u)
 for p,ix in pi.items():rows.append(dict(rule=name,pattern='>'.join(p),support=v[:,ix].mean(),selected=bool(v[:,ix].mean()>=.1 and (v[:,ix]>=.1).sum()>=3)))
pd.DataFrame(rows).to_csv(OUT/'duration_censor_sensitivity.csv',index=False)
# Every D run is a non-overlapping anchor within a cell-window, outcomes partition anchors.
anchors=[]
for e,i in enumerate(starts):
 for j in range(S.shape[1]):
  rr=runs(S[i:i+13,j])
  for k,(v,a,b) in enumerate(rr):
   if v!='D':continue
   later=rr[k+1:]; nd=next((a2 for v2,a2,b2 in later if v2=='D'),13); nn=next((a2 for v2,a2,b2 in later if v2=='N'),13)
   outcome='return_before_next_drought' if nn<nd else ('renewed_drought_before_return' if nd<13 else 'no_return_observed_by_window_end')
   anchors.append(dict(episode=E.event_id.iloc[e],cell=cells[j],start_offset=a,duration=b-a+1,left_censored=a==0,right_censored=b==12,outcome=outcome))
pd.DataFrame(anchors).to_csv(OUT/'exclusive_drought_run_outcomes.csv',index=False)
# Seasonal first-order Markov model per cell, fit all valid historical transitions.
# Conditional initial fields are observed. Draws independent across cells; diagnostic only.
A=np.vectorize({'D':0,'M':1,'N':2,'?':-1}.get)(S);C=S.shape[1];cdf=np.zeros((12,C,3,3));smoothing=.5
for m in range(1,13):
 ii=np.where((dates.month==m)&(np.arange(len(dates))>0))[0];ii=ii[ii>2]
 for j in range(C):
  counts=np.full((3,3),smoothing)
  np.add.at(counts,(A[ii-1,j],A[ii,j]),1)
  cdf[m-1,j]=np.cumsum(counts/counts.sum(1,keepdims=True),axis=1)
rng=np.random.default_rng(20261116);B=1999;nulls={k:[] for k in ['seasonal_markov','seasonal_block6']}
# Generate one full spatial field series per episode; block resampling preserves spatial covariation within blocks.
for b in range(B):
 for mode in nulls:
  sim=np.empty((13*len(starts),C),dtype='<U1')
  for e,start in enumerate(starts):
   if mode=='seasonal_markov':
    cur=A[start].copy();sim[e*13]=np.array(list('DMN'))[cur]
    for t in range(1,13):
     probs=cdf[dates[start+t].month-1,np.arange(C),cur];u=rng.random(C);cur=(u[:,None]>probs).sum(1);sim[e*13+t]=np.array(list('DMN'))[cur]
   else:
    for t in [0,6,12]:
     n=min(6,13-t);eligible=np.where((dates.month==dates[start+t].month)&(np.arange(len(dates))>=2)&(np.arange(len(dates))<=len(dates)-n))[0]
     src=rng.choice(eligible);sim[e*13+t:e*13+t+n]=S[src:src+n]
  nulls[mode].append(supports(sim,list(range(0,13*len(starts),13))).mean(0))
 if (b+1)%50==0:print('null replicates',b+1,flush=True)
rows=[]
for mode,x in nulls.items():
 x=np.array(x);pv=(1+(x>=obs.mean(0)).sum(0))/(B+1)
 order=np.argsort(pv);adj=np.empty(len(P));adj[order]=np.maximum.accumulate(np.minimum(1,pv[order]*(len(P)-np.arange(len(P)))))
 for p,ix in pi.items():rows.append(dict(model=mode,pattern='>'.join(p),observed=obs[:,ix].mean(),null_median=np.median(x[:,ix]),null_low=np.quantile(x[:,ix],.025),null_high=np.quantile(x[:,ix],.975),p_upper=pv[ix],p_holm=adj[ix],selected=bool(selected[ix])))
pd.DataFrame(rows).to_csv(OUT/'persistence_baselines.csv',index=False)
# Refit LOEO SPI with narrower raw-month exclusion; calibration still guards accumulation.
panel=pd.read_parquet(ROOT/'source_data/monthly_climate_panel.parquet');panel.date=pd.to_datetime(panel.date);R=panel.pivot(index='date',columns='cell_id',values='rainfall_mm').to_numpy();ref=(dates.year>=1991)&(dates.year<=2020)
rows=[]
for hold,ev in enumerate(E.itertuples()):
 start=pd.Timestamp(ev.start_center_month)-pd.DateOffset(months=2);end=max(pd.Timestamp(ev.end_center_month),pd.Timestamp(ev.start_center_month)+pd.DateOffset(months=12))
 sp,_,audit=calibrate(R,dates,ref&~((dates>=start)&(dates<=end)));v=supports(states(sp),starts)
 for p,ix in pi.items():
  train=np.delete(v[:,ix],hold);rows.append(dict(heldout=ev.event_id,pattern='>'.join(p),selected=bool(train.mean()>=.1 and (train>=.1).sum()>=3),heldout_support=v[hold,ix],minimum_reference=int(audit.n.min()),valid_fits=int((audit.status=='ok').sum())))
pd.DataFrame(rows).to_csv(OUT/'narrow_buffer_loeo.csv',index=False)
print('Complete',flush=True)
