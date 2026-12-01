from pathlib import Path
import sys,subprocess
r=Path(__file__).resolve().parent
sys.path.insert(0,str(r/'episode_v3'))
import episode_analysis,episode_core,episode_baselines
episode_analysis.main(r/'episode_v3')
episode_core.main(r/'episode_v3')
episode_baselines.main(r/'episode_v3')
subprocess.run([sys.executable,str(r/'complete_analysis.py')],check=True)
subprocess.run([sys.executable,str(r/'station_check.py')],check=True)
subprocess.run([sys.executable,str(r/'review_supplement/recompute_review_tables.py')],check=True)
print('Replication completed. See episode_v3/results, results and review_supplement/recomputed.')
