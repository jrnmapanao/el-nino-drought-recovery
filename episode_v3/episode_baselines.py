from pathlib import Path
from collections import Counter
import pandas as pd

def main(root):
    root=Path(root);o=root/'results';a=pd.read_csv(o/'cell_episode_behaviour.csv');counts=[];freq=[]
    for e,g in a.groupby('episode_id',sort=False):
        c=Counter();n=Counter()
        for z in g.sequence:
            n.update(z);c.update(zip(z,z[1:]))
        for s in 'DMN':
            freq.append(dict(episode_id=e,state=s,months=n[s],fraction=n[s]/(len(g)*13)))
            den=sum(c[(s,t)] for t in 'DMN')
            for t in 'DMN':counts.append(dict(episode_id=e,from_state=s,to_state=t,count=c[(s,t)],conditional_fraction=c[(s,t)]/den if den else None))
    pd.DataFrame(counts).to_csv(o/'first_order_transition_baseline.csv',index=False);pd.DataFrame(freq).to_csv(o/'state_frequency_baseline.csv',index=False)
    timing=pd.read_csv(o/'pattern_match_timing.csv');timing.groupby('pattern').agg(cell_episode_matches=('cell_id','size'),median_start_offset=('start_offset','median'),median_duration_months=('duration_months','median'),q25_duration=('duration_months',lambda x:x.quantile(.25)),q75_duration=('duration_months',lambda x:x.quantile(.75)),right_censored_fraction=('right_censored','mean')).to_csv(o/'pattern_duration_summary.csv')
if __name__=='__main__':main(Path(__file__).parent)
