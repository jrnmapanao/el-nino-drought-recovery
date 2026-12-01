"""Full historical episode sensitivity: retain actual durations, without equal-length claims."""
from pathlib import Path
import pandas as pd
import numpy as np
from episode_analysis import runs,support,selected

def main(root):
    root=Path(root);out=root/'results';S=pd.read_csv(out/'states_monthly.csv',index_col=0,parse_dates=True);E=pd.read_csv(root/'context/historical_enso_event_register.csv');E=E[E.phase=='El Niño'];ids=E.event_id.tolist();db=[];meta=[];rows=[]
    for e in E.itertuples():
        z=S.loc[e.start_center_month:e.end_center_month]
        for j,c in enumerate(S.columns):
            a=z[c].to_numpy()
            if '?' in a:continue
            rr=runs(a);db.append(tuple(x[0] for x in rr));meta.append((e.event_id,j,0,rr));on=[k for k in range(1,len(a)) if a[k]=='D' and a[k-1]!='D'];ret=[k for k in range(1,len(a)) if a[k]=='N' and a[k-1]!='N'];returns=[k for k in ret if any(a[:k]=='D')]
            rows.append(dict(episode_id=e.event_id,cell_id=c,episode_months=len(a),drought_months=int(sum(a=='D')),drought_fraction=float(np.mean(a=='D')),starts_in_drought=a[0]=='D',has_drought='D' in a,return_after_drought=bool(returns),renewed_drought=any(r<o for r in returns for o in on),run_sequence='>'.join(db[-1])))
    a=pd.DataFrame(rows);a.to_csv(out/'actual_episode_cell_behaviour.csv',index=False)
    a.groupby('episode_id',sort=False).agg(episode_months=('episode_months','first'),cells=('cell_id','size'),mean_drought_months=('drought_months','mean'),mean_drought_fraction=('drought_fraction','mean'),drought_share=('has_drought','mean'),return_after_drought_share=('return_after_drought','mean'),renewed_drought_share=('renewed_drought','mean')).reset_index().to_csv(out/'actual_episode_summary.csv',index=False)
    sup,_,_=support(db,meta,ids);pd.DataFrame([dict(pattern='>'.join(p),mean_episode_support=np.mean(v),episodes_ge10=sum(v>=.1),selected=selected(v)) for p,v in sup.items()]).sort_values('mean_episode_support',ascending=False).to_csv(out/'actual_episode_patterns.csv',index=False)
    return a
if __name__=='__main__':main(Path(__file__).parent)

def plots(root):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    import json
    root=Path(root);out=root/'results';fig=out/'figures';fig.mkdir(exist_ok=True);E=pd.read_csv(root/'context/historical_enso_event_register.csv');E=E[E.phase=='El Niño'];ids=E.event_id.tolist();labels=[a[3:7]+'–'+b[:4] for a,b in zip(ids,E.end_center_month)];S=pd.read_csv(out/'states_monthly.csv',index_col=0,parse_dates=True);B=pd.read_csv(out/'actual_episode_summary.csv').set_index('episode_id').reindex(ids)
    h=np.full((13,20),np.nan)
    for k,e in enumerate(E.itertuples()):
        z=S.loc[e.start_center_month:e.end_center_month];h[k,:len(z)]=z.eq('D').mean(axis=1)*100
    f,ax=plt.subplots(figsize=(12,6));cmap=plt.get_cmap('Reds').copy();cmap.set_bad('#e9edf1');im=ax.imshow(h,cmap=cmap,vmin=0,vmax=100,aspect='auto');ax.set_yticks(range(13),labels);ax.set_xticks(range(20));ax.set(xlabel='Month offset within the historical episode',title='Drought prevalence inside actual El Niño episode boundaries');f.colorbar(im,ax=ax,label='% of cells with SPI3 ≤ −1');f.savefig(fig/'15_actual_episode_heatmap.png',bbox_inches='tight',dpi=150);f.savefig(fig/'15_actual_episode_heatmap.pdf',bbox_inches='tight');plt.close(f)
    f,ax=plt.subplots(figsize=(12,5));y=np.arange(13);ax.bar(y-.22,B.drought_share*100,width=.22,label='Any drought',color='#bc4846');ax.bar(y,B.return_after_drought_share*100,width=.22,label='Return after drought',color='#2767b1');ax.bar(y+.22,B.renewed_drought_share*100,width=.22,label='Drought → return → drought',color='#268267');ax.set_xticks(y,labels,rotation=40);ax.set(ylabel='% of 188 cells',title='Observed behaviours within historical El Niño episodes');ax.legend(fontsize=9);f.savefig(fig/'16_actual_episode_behaviours.png',bbox_inches='tight',dpi=150);f.savefig(fig/'16_actual_episode_behaviours.pdf',bbox_inches='tight');plt.close(f)
    p=fig/'captions.json';caps=json.loads(p.read_text()) if p.exists() else [];caps=[x for x in caps if not x['file'].startswith(('15_','16_'))];caps.extend([dict(file='15_actual_episode_heatmap.png',caption='Only centre months inside each historical ONI episode. Grey cells are outside the episode, not missing rainfall. Unequal lengths are retained; timing is retrospective.'),dict(file='16_actual_episode_behaviours.png',caption='All fractions use 188 cells. Return means a non-deficit state after an earlier drought within the episode. Renewed drought requires drought before and after the return. Longer episodes allow more opportunities for transitions; these are descriptive, unequal-duration comparisons.')]);p.write_text(json.dumps(caps,indent=2))
