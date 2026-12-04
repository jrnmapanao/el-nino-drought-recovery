from pathlib import Path
import json,numpy as np,pandas as pd,matplotlib.pyplot as plt
from matplotlib.patches import Patch
import argparse
p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,default=Path('figures'));args=p.parse_args();r=args.root;o=args.output;o.mkdir(exist_ok=True,parents=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'pdf.fonttype':42})
E=pd.read_csv(r/'context/historical_enso_event_register.csv');E=E[E.phase.eq('El Niño')];S=pd.read_csv(r/'results/states_monthly.csv',index_col=0,parse_dates=True)
H=np.full((13,20),np.nan)
for j,e in enumerate(E.itertuples()):
 st=S.loc[e.start_center_month:e.end_center_month];H[j,:len(st)]=st.eq('D').mean(axis=1)*100
fig,ax=plt.subplots(figsize=(10,5.35));c=plt.get_cmap('Reds').copy();c.set_bad('#dddddd');im=ax.imshow(H,aspect='auto',vmin=0,vmax=100,cmap=c);ax.set_yticks(range(13),[f'{a[:7]} to {b[:7]}' for a,b in zip(E.start_center_month,E.end_center_month)]);ax.set_xticks(range(20),range(1,21));ax.set_xlabel('Month from historical episode onset');ax.legend(handles=[Patch(color='#dddddd',label='Outside episode')],loc='lower center',bbox_to_anchor=(.5,1),frameon=False);fig.colorbar(im,ax=ax,label='Cells in drought (%)',pad=.04,shrink=.9);fig.tight_layout()
for ext in ['pdf','png']:fig.savefig(o/f'Figure_1.{ext}',dpi=400,bbox_inches='tight')
plt.close(fig)
G=pd.read_csv(r/'source_data/grid_cells.csv');A=pd.read_csv(r/'results/cell_episode_behaviour.csv');boundary=json.loads((r/'source_data/nueva_ecija_boundary.geojson').read_text());metrics=[('has_drought','Any drought'),('return_after_drought','Return after drought'),('renewed_drought','Drought after return')];v=A.groupby('cell_id')[[x[0] for x in metrics]].mean().reindex(G.cell_id)
fig,axs=plt.subplots(1,3,figsize=(11,4),layout='constrained')
for ax,(col,title) in zip(axs,metrics):
 for f in boundary['features']:
  ge=f['geometry'];polys=ge['coordinates'] if ge['type']=='MultiPolygon' else [ge['coordinates']]
  for poly in polys:
   for ring in poly:
    a=np.asarray(ring);ax.plot(a[:,0],a[:,1],c='#666',lw=.6)
 z=ax.scatter(G.longitude,G.latitude,c=v[col]*100,cmap='Reds',vmin=0,vmax=100,marker='s',s=18);ax.set_aspect(1/np.cos(np.deg2rad(15.6)));ax.set_title(title,fontsize=10);ax.set_xlabel('Longitude (°E)');ax.tick_params(labelsize=8)
axs[0].set_ylabel('Latitude (°N)');fig.colorbar(z,ax=axs,shrink=.85,label='Windows meeting condition (%)',pad=.025)
for ext in ['pdf','png']:fig.savefig(o/f'Figure_2.{ext}',dpi=400,bbox_inches='tight')
plt.close(fig)

from matplotlib.patches import Rectangle
ex={'dates':pd.date_range('2002-06-01',periods=13,freq='MS').strftime('%Y-%m').tolist(),'examples':[]}
for cell in ['NE_0006','NE_0010']:
 v=''.join(S.loc['2002-06-01':'2003-06-01',cell]);assert v.count('D')==5;ex['examples'].append([cell,v,None])
fig=plt.figure(figsize=(10,5.5));gs=fig.add_gridspec(2,1,height_ratios=[1.05,1.45],hspace=.45)
a=fig.add_subplot(gs[0]);a.set_axis_off();labels=['Local rainfall\nand boundary','Local SPI3\ncalibration','Runs with dates\nand durations','Mining and\nsensitivity checks','Historical\ninterpretation']
for i,l in enumerate(labels):
 x=i*2;a.add_patch(Rectangle((x,.5),1.75,.65,facecolor='#edf1f4',edgecolor='#53616b'));a.text(x+.875,.825,l,ha='center',va='center',fontsize=10)
 if i<4:a.annotate('',xy=(x+1.98,.825),xytext=(x+1.77,.825),arrowprops=dict(arrowstyle='->',color='#53616b'))
a.set_xlim(-.1,9.9);a.set_ylim(0,1.6);a.text(0,1.4,'Workflow for provincial replication',fontsize=12,weight='bold');a.text(5,.1,'Local observations and advisories are needed before operational use.',ha='center',fontsize=10)
a=fig.add_subplot(gs[1]);colors={'D':'#a62d2d','M':'#f1bf78','N':'#d8e8e2'}
for j,(cell,v,runs) in enumerate(ex['examples']):
 for i,st in enumerate(v):
  a.add_patch(Rectangle((i,j),1,.65,facecolor=colors[st],edgecolor='white'));a.text(i+.5,j+.325,st,ha='center',va='center',color='white' if st=='D' else 'black',fontsize=11)
a.set_xlim(0,13);a.set_ylim(1.8,-.45);a.set_yticks([.325,1.325],['NE_0006','NE_0010']);a.set_xticks([i+.5 for i in range(13)],ex['dates'],rotation=45,ha='right',fontsize=8);a.tick_params(length=0);a.set_title('Equal drought-month counts, different histories: June 2002–June 2003',loc='left',fontsize=12,pad=12)
for sp in a.spines.values():sp.set_visible(False)
fig.subplots_adjust(left=.12,right=.98,bottom=.19,top=.97)

fig.canvas.draw()
for i,ax in enumerate(fig.axes):
 bbox=ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted()).expanded(1.03,1.08)
 for ext in ['pdf','png']:fig.savefig(o/f'Figure_{i+3}.{ext}',bbox_inches=bbox,dpi=300)
plt.close(fig)
