"""Episode-centred retrospective sequential mining; approved study title retained."""
from pathlib import Path
from collections import defaultdict
from itertools import product, combinations
import json, hashlib, sys
import numpy as np
import pandas as pd
from scipy.stats import gamma, norm
TITLE='When the Rains Fail or Return: Sequential Pattern Mining of Drought Onset and Rainfall Recovery during El Niño'
PROTOCOL=dict(version='3.0',title=TITLE,record='1981–2025',reference='1991–2020',primary='13 months starting at first historical ONI El Niño centre month',states={'D':'SPI3 <= -1','M':'-1 < SPI3 < 0','N':'SPI3 >= 0'},patterns='prefix projection on contiguous state runs, length 2–4; each cell-episode counted once',selection='equal-episode mean cell support >=0.10 and >=0.10 within at least three episodes',controls='13 consecutive neutral centre months; same start calendar month; unique windows',validation='leave-one-El-Niño-episode-out; refit reference excluding full held-out episode context and raw SPI warm-up',sensitivity=['one skipped run','monthly rainfall percentile states','support 5% and 20%','spatial quadrants'],null='200 calendar-month-preserving permutations of whole spatial SPI fields; exploratory ordering check',bootstrap='1000 whole-episode resamples',status='retrospective exploratory redesign after earlier results; not prospective validation',seed=20261109)

def runs(seq):
    out=[]
    for i,v in enumerate(seq):
        if not out or out[-1][0]!=v:out.append([v,i,i])
        else:out[-1][2]=i
    return out

def mine(db,min_count=1,maxlen=4,maxstep=1):
    """Prefix projection retains all ending positions and deduplicates sequence support."""
    found={};initial=defaultdict(set)
    for sid,s in enumerate(db):
        for i,t in enumerate(s):initial[t].add((sid,i))
    def grow(p,occ):
        ids={sid for sid,i in occ}
        if len(ids)<min_count:return
        if len(p)>=2:found[p]=ids
        if len(p)==maxlen:return
        ext=defaultdict(set)
        for sid,i in occ:
            for j in range(i+1,min(i+maxstep+1,len(db[sid]))):ext[db[sid][j]].add((sid,j))
        for t,o in ext.items():grow(p+(t,),o)
    for t,o in initial.items():grow((t,),o)
    return found

def verify_miner():
    rng=np.random.default_rng(12)
    for step in (1,2):
        for _ in range(30):
            db=[tuple(rng.choice(list('DMN'),rng.integers(2,9))) for i in range(12)];exact=defaultdict(set)
            for sid,s in enumerate(db):
                for n in (2,3,4):
                    for ix in combinations(range(len(s)),n):
                        if all(b-a<=step for a,b in zip(ix,ix[1:])):exact[tuple(s[j] for j in ix)].add(sid)
            assert mine(db)==dict(exact) if step==1 else mine(db,maxstep=step)==dict(exact)
    return '60 exhaustive comparisons passed'

def calibrate(R,dates,mask):
    sums=pd.DataFrame(R).rolling(3).sum().to_numpy();valid=pd.Series(mask).rolling(3).sum().eq(3).to_numpy()
    spi=np.full_like(R,np.nan);pct=np.full_like(R,np.nan);audit=[]
    for j in range(R.shape[1]):
        for m in range(1,13):
            target=dates.month==m;x=sums[target&valid,j];x=x[np.isfinite(x)];pos=x[x>0]
            rec=dict(cell_index=j,month=m,n=len(x),positive=len(pos),status='insufficient')
            if len(x)>=20 and len(pos)>=10 and np.std(pos)>1e-10:
                try:
                    a,_,scale=gamma.fit(pos,floc=0);q=np.mean(x==0)
                    spi[target,j]=norm.ppf(np.clip(q+(1-q)*gamma.cdf(sums[target,j],a,scale=scale),1e-6,1-1e-6))
                    rec.update(status='ok',shape=a,scale=scale,zero_fraction=q)
                except (ValueError,RuntimeError):rec['status']='fit_failed'
            z=np.sort(R[target&mask,j]);z=z[np.isfinite(z)]
            if len(z)>=20:
                v=R[target,j];pct[target,j]=(np.searchsorted(z,v,'left')+np.searchsorted(z,v,'right'))/(2*len(z))
            audit.append(rec)
    return spi,pct,pd.DataFrame(audit)

def states(a,percentile=False):
    return np.where(~np.isfinite(a),'?',np.where(a<=(.158655 if percentile else -1),'D',np.where(a<(.5 if percentile else 0),'M','N')))

def database(S,dates,starts,ids):
    db=[];meta=[];lookup={d:i for i,d in enumerate(dates)}
    for eid,start in zip(ids,starts):
        i=lookup[pd.Timestamp(start)]
        for j in range(S.shape[1]):
            z=S[i:i+13,j]
            if len(z)!=13 or '?' in z:continue
            rr=runs(z);db.append(tuple(r[0] for r in rr));meta.append((eid,j,i,rr))
    return db,meta

def support(db,meta,ids,maxstep=1):
    patterns=mine(db,maxstep=maxstep);out={}
    eid=np.array([x[0] for x in meta]);den=np.array([sum(eid==e) for e in ids])
    for p,ii in patterns.items():
        hit=eid[list(ii)];out[p]=np.array([sum(hit==e)/d if d else np.nan for e,d in zip(ids,den)])
    return out,patterns,den

def selected(x,thr=.1):return np.nanmean(x)>=thr and np.sum(x>=thr)>=3

def main(root):
    root=Path(root);out=root/'results';out.mkdir(exist_ok=True)
    (out/'protocol_v3.json').write_text(json.dumps(PROTOCOL,indent=2));(out/'protocol_sha256.txt').write_text(hashlib.sha256((out/'protocol_v3.json').read_bytes()).hexdigest())
    print(verify_miner(),flush=True)
    panel=pd.read_parquet(root/'source_data/monthly_climate_panel.parquet');panel.date=pd.to_datetime(panel.date)
    grid=pd.read_csv(root/'source_data/grid_cells.csv').sort_values('cell_id').reset_index(drop=True)
    assert not panel.duplicated(['date','cell_id']).any()
    dates=pd.DatetimeIndex(sorted(panel.date.unique()));R=panel.pivot(index='date',columns='cell_id',values='rainfall_mm').reindex(index=dates,columns=grid.cell_id).to_numpy()
    assert R.shape==(540,188) and np.isfinite(R).all() and (R>=0).all()
    events=pd.read_csv(root/'context/historical_enso_event_register.csv');ens=events[events.phase=='El Niño'].copy();ids=ens.event_id.tolist();starts=pd.to_datetime(ens.start_center_month).tolist()
    oni=pd.read_csv(root/'context/noaa_oni_context.csv',parse_dates=['date']).set_index('date').reindex(dates)
    ref=(dates.year>=1991)&(dates.year<=2020);spi,pct,audit=calibrate(R,dates,ref);audit.to_csv(out/'calibration_reference.csv',index=False)
    S=states(spi);db,meta=database(S,dates,starts,ids);sup,hits,den=support(db,meta,ids)
    pd.DataFrame(spi,index=dates,columns=grid.cell_id).rename_axis('date').to_csv(out/'spi3_monthly.csv')
    pd.DataFrame(S,index=dates,columns=grid.cell_id).rename_axis('date').to_csv(out/'states_monthly.csv')
    samples=[];full=[];durations=[]
    for row in ens.itertuples():
        start=pd.Timestamp(row.start_center_month);end=pd.Timestamp(row.end_center_month);ii=np.where((dates>=start-pd.DateOffset(months=6))&(dates<=end+pd.DateOffset(months=6)))[0]
        for t in ii:
            for j in range(len(grid)):
                full.append((row.event_id,grid.cell_id[j],dates[t],(dates[t].year-start.year)*12+dates[t].month-start.month,float(spi[t,j]),S[t,j],oni.phase.iloc[t],str(oni.event_id.iloc[t])))
    fullframe=pd.DataFrame(full,columns=['episode_id','cell_id','date','onset_offset','spi3','state','historical_phase','active_oni_event'])
    fullframe.to_csv(out/'full_episode_trajectories.tmp',index=False)
    (out/'full_episode_trajectories.tmp').replace(out/'full_episode_trajectories.csv')
    assert len(pd.read_csv(out/'full_episode_trajectories.csv'))==len(fullframe)
    print('Full trajectories:',len(fullframe),'rows;',fullframe.episode_id.nunique(),'episodes',flush=True)
    for sid,(eid,j,i,rr) in enumerate(meta):
        z=S[i:i+13,j];on=[k for k in range(1,13) if z[k]=='D' and z[k-1]!='D'];ret=[k for k in range(1,13) if z[k]=='N' and z[k-1]!='N'];stable=[k for k in ret if k+2<13 and all(z[k:k+3]=='N')]
        samples.append(dict(episode_id=eid,cell_id=grid.cell_id[j],sequence=''.join(z),run_sequence='>'.join(db[sid]),starts_in_drought=z[0]=='D',has_drought='D' in z,drought_months=sum(z=='D'),first_observed_onset=on[0] if on else np.nan,first_return=ret[0] if ret else np.nan,first_persistent_return=stable[0] if stable else np.nan,renewed_drought=any(any(z[:a]=='D') and a<b for a in ret for b in on),return_after_drought=any(any(z[:a]=='D') for a in ret),first_drought_return=next((a for a in ret if any(z[:a]=='D')),np.nan),longest_drought=max([b-a+1 for v,a,b in rr if v=='D'] or [0])))
        for k,(v,a,b) in enumerate(rr):durations.append((eid,grid.cell_id[j],k,v,a,b,b-a+1,a==0,b==12))
    sample=pd.DataFrame(samples);sample.to_csv(out/'cell_episode_behaviour.csv',index=False)
    pd.DataFrame(durations,columns=['episode_id','cell_id','run','state','start_offset','end_offset','months','left_censored','right_censored']).to_csv(out/'state_run_durations.csv',index=False)
    summary=sample.groupby('episode_id',sort=False).agg(cells=('cell_id','size'),drought_share=('has_drought','mean'),starts_in_drought_share=('starts_in_drought','mean'),mean_drought_months=('drought_months','mean'),renewed_drought_share=('renewed_drought','mean'),return_after_drought_share=('return_after_drought','mean'),mean_longest_drought=('longest_drought','mean'),median_first_onset=('first_observed_onset','median'),median_first_return=('first_return','median')).reset_index();summary.to_csv(out/'episode_behaviour_summary.csv',index=False)
    # Calendar-matched strict neutral controls; overlapping controls are not independent.
    controls=[];neutral=oni.phase.eq('Neutral').to_numpy()
    for i in range(len(dates)-12):
        if neutral[i:i+13].all() and dates[i].month in {s.month for s in starts}:controls.append(i)
    ctrlids=[dates[i].strftime('NEUTRAL_%Y%m') for i in controls];cdb,cm=database(S,dates,[dates[i] for i in controls],ctrlids)
    cs,ch,cd=support(cdb,cm,ctrlids) if controls else ({},{},[])
    pd.DataFrame({'control_id':ctrlids,'start_date':[dates[i] for i in controls],'start_month':[dates[i].month for i in controls]}).to_csv(out/'neutral_control_register.csv',index=False)
    rng=np.random.default_rng(PROTOCOL['seed']);rows=[];patterns=sorted(sup)
    for p in patterns:
        v=sup[p];ci=np.quantile([np.nanmean(v[rng.integers(0,len(ids),len(ids))]) for _ in range(1000)],[.025,.975]);cv=cs.get(p,np.zeros(len(ctrlids)));matched=[]
        for st in starts:
            ix=[k for k,i in enumerate(controls) if dates[i].month==st.month];matched.append(np.mean(cv[ix]) if ix else np.nan)
        covered=np.isfinite(matched);warm=np.mean(v[covered]) if any(covered) else np.nan;nc=np.nanmean(matched) if any(covered) else np.nan
        rows.append(dict(pattern='>'.join(p),length=len(p),mean_episode_support=np.mean(v),episodes_ge10=int(sum(v>=.1)),selected=selected(v),support_ci_low=ci[0],support_ci_high=ci[1],matched_episode_count=sum(covered),matched_warm_support=warm,matched_neutral_support=nc,support_difference=warm-nc))
    catalogue=pd.DataFrame(rows).sort_values('mean_episode_support',ascending=False);catalogue.to_csv(out/'pattern_catalogue.csv',index=False)
    pd.DataFrame([dict(pattern='>'.join(p),episode_id=e,support=v) for p in patterns for e,v in zip(ids,sup[p])]).to_csv(out/'pattern_episode_support.csv',index=False)
    # Earliest primary match timing, including original run duration and right censoring.
    matches=[]
    for p,ii in hits.items():
        if not selected(sup[p]):continue
        for sid in sorted(ii):
            eid,j,i,rr=meta[sid];seq=db[sid];k=next(k for k in range(len(seq)-len(p)+1) if seq[k:k+len(p)]==p);r=rr[k:k+len(p)]
            matches.append(dict(pattern='>'.join(p),episode_id=eid,cell_id=grid.cell_id[j],start_offset=r[0][1],end_offset=r[-1][2],duration_months=r[-1][2]-r[0][1]+1,run_durations='>'.join(str(b-a+1) for v,a,b in r),right_censored=r[-1][2]==12))
    pd.DataFrame(matches).to_csv(out/'pattern_match_timing.csv',index=False)
    # Leave-one-episode-out calibration and discovery.
    cvrows=[];foldaudit=[]
    for hold,row in enumerate(ens.itertuples()):
        start=pd.Timestamp(row.start_center_month)-pd.DateOffset(months=8);end=max(pd.Timestamp(row.end_center_month)+pd.DateOffset(months=6),pd.Timestamp(row.start_center_month)+pd.DateOffset(months=12))
        mask=ref&~((dates>=start)&(dates<=end));sp,_,a=calibrate(R,dates,mask);a.to_csv(out/f'calibration_exclude_{row.event_id}.csv',index=False)
        fdb,fmeta=database(states(sp),dates,starts,ids);fs,_,fd=support(fdb,fmeta,ids)
        for p,v in fs.items():
            train=np.delete(v,hold);choose=selected(train)
            if choose:cvrows.append(dict(held_out=row.event_id,pattern='>'.join(p),discovery_support=np.nanmean(train),heldout_support=v[hold],recurs_ge10=v[hold]>=.1))
        foldaudit.append(dict(episode_id=row.event_id,excluded_start=str(start.date()),excluded_end=str(end.date()),valid_fits=int(sum(a.status=='ok')),total_fits=len(a),heldout_cells=int(fd[hold])))
        print('episode fold',row.event_id,'valid fits',sum(a.status=='ok'),flush=True)
    cv=pd.DataFrame(cvrows);cv.to_csv(out/'leave_one_episode_out.csv',index=False);pd.DataFrame(foldaudit).to_csv(out/'fold_audit.csv',index=False)
    stability=cv.groupby('pattern').agg(selected_folds=('held_out','size'),recurring_folds=('recurs_ge10','sum'),mean_heldout_support=('heldout_support','mean')).reset_index();stability.to_csv(out/'pattern_stability.csv',index=False)
    sens=[]
    for name,arr,step,thr in [('one_skipped_run',S,2,.1),('monthly_percentiles',states(pct,True),1,.1),('support_05',S,1,.05),('support_20',S,1,.2)]:
        dd,mm=database(arr,dates,starts,ids);ss,_,_=support(dd,mm,ids,step)
        for p,v in ss.items():sens.append(dict(analysis=name,pattern='>'.join(p),support=np.mean(v),selected=selected(v,thr)))
    pd.DataFrame(sens).to_csv(out/'sensitivity_patterns.csv',index=False)
    # Spatial diagnostics, not independent replicates.
    quad=np.where(grid.longitude>=grid.longitude.median(),'E','W')+np.where(grid.latitude>=grid.latitude.median(),'N','S');spatial=[]
    for q in sorted(set(quad)):
        inds=[k for k,m in enumerate(meta) if quad[m[1]]==q];dd=[db[k] for k in inds];mm=[meta[k] for k in inds];ss,_,_=support(dd,mm,ids)
        for p,v in ss.items():spatial.append(dict(quadrant=q,pattern='>'.join(p),support=np.nanmean(v)))
    pd.DataFrame(spatial).to_csv(out/'spatial_block_support.csv',index=False)
    # Surrogate comparison preserves calendar-month fields but breaks temporal order.
    null=defaultdict(list)
    for b in range(200):
        ix=np.arange(len(dates))
        for m in range(1,13):ii=np.where((dates.month==m)&np.isfinite(spi).all(axis=1))[0];ix[ii]=rng.permutation(ii)
        dd,mm=database(S[ix],dates,starts,ids);ss,_,_=support(dd,mm,ids)
        for p in patterns:null[p].append(np.mean(ss.get(p,np.zeros(len(ids)))))
    pd.DataFrame([dict(pattern='>'.join(p),observed=np.mean(sup[p]),null_median=np.median(null[p]),null_p025=np.quantile(null[p],.025),null_p975=np.quantile(null[p],.975),above_null_p975=np.mean(sup[p])>np.quantile(null[p],.975)) for p in patterns]).to_csv(out/'ordering_surrogate_check.csv',index=False)
    counts=dict(raw_records=len(panel),grid_cells=len(grid),months=len(dates),el_nino_episodes=len(ens),la_nina_episodes=int(sum(events.phase=='La Niña')),cell_episode_sequences=len(db),selected_patterns=int(catalogue.selected.sum()),candidate_patterns=len(catalogue),neutral_control_windows=len(controls),valid_reference_fits=int(sum(audit.status=='ok')),total_reference_fits=len(audit),loeo_folds=len(foldaudit),surrogates=200,bootstrap_replicates=1000,tests=verify_miner(),status='completed retrospective episode analysis; no prospective or LGU validation')
    (out/'summary.json').write_text(json.dumps(counts,indent=2));print(json.dumps(counts,indent=2),flush=True)
    return counts
if __name__=='__main__':main(Path(__file__).parent)
