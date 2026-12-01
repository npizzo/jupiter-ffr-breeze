"""Select publication time-series cadence; retain full analysis on the compute system."""
import json,sys
from pathlib import Path
r=json.loads(Path(sys.argv[1]).read_text())
for c in r['cases'].values():
 c['series_sampling']={'analysis_points':len(c['series']),'public_interval':50,'additional_public_times':[100],'note':'Plots and summaries use all saved times; public series retains t0,t100,and multiples of50. Full series remains on Unity.'}
 c['series']=[d for d in c['series'] if d['time']==100 or abs(d['time']/50-round(d['time']/50))<1e-9]
Path(sys.argv[2]).write_text(json.dumps(r,separators=(',',':'))+'\n')
