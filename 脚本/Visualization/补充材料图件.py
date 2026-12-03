#!/usr/bin/env python3
"""Redraw supplementary figures from saved JSON; never rerun simulations."""
from pathlib import Path
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import font_manager
R=Path(__file__).resolve().parents[2]
for fn in ('Times.TTF','Timesbd.TTF','Timesi.TTF','Timesbi.TTF'):
 p=Path.home()/'.fonts'/fn
 if not p.exists():raise FileNotFoundError(f'Install Times New Roman from data/字体/times32.exe: {p}')
 font_manager.fontManager.addfont(str(p))
plt.rcParams.update({'font.family':'Times New Roman','font.size':13.5,'axes.titlesize':14,'axes.labelsize':13.5,'xtick.labelsize':12.5,'ytick.labelsize':12.5,'legend.fontsize':12.5,'axes.edgecolor':'black','axes.linewidth':0.8,'axes.labelcolor':'black','axes.spines.top':False,'axes.spines.right':False,'xtick.color':'black','ytick.color':'black','xtick.direction':'out','ytick.direction':'out','xtick.major.width':0.7,'ytick.major.width':0.7,'mathtext.fontset':'custom','mathtext.rm':'Times New Roman','mathtext.it':'Times New Roman:italic','mathtext.bf':'Times New Roman:bold','mathtext.cal':'Times New Roman:italic','axes.unicode_minus':False})
C={'hold':'#687581','fast':'#AD762F','medium':'#203758','slow':'#725C46'}
LS={'hold':'-','fast':'--','medium':'-','slow':'-.'}
L={'hold':'Hold output','fast':'Fast (0.5 × AAT)','medium':'Medium (1 × AAT)','slow':'Slow (2 × AAT)'}
j=json.loads((R/'结果/水量缓冲_降载机制对照.json').read_text())['cases']
fig,axs=plt.subplots(4,2,figsize=(13.3,12),sharex='col',constrained_layout=True)
for col,(case,v) in enumerate(j.items()):
 for label,run in v['series'].items():
  tt=np.array(run['time_s']); end=v['trajectories'][label]['actual_stop_s'];mask=np.ones(len(tt),bool) if end is None else tt<end
  x=(tt[mask]-v['alarm_s'])/60
  ys=[np.asarray(run['power_MW'])[mask],np.asarray(run['loss_m3_s'])[mask],np.asarray(run['water_m3'])[mask]-v['water_boundary_m3'],np.array([np.nan if a is None else a/60 for a in run['AET_water_s']])[mask]]
  for ax,y in zip(axs[:,col],ys):ax.plot(x,y,color=C[label],label=L[label],lw=1.7,ls=LS[label])
  if end is not None:
   for ax in axs[:,col]:ax.axvline((end-v['alarm_s'])/60,color=C[label],lw=.65,alpha=.3,ls=':')
 axs[0,col].set_title('(a)' if col==0 else '(b)',loc='left',fontweight='bold');axs[2,col].axhline(0,color='#B52C29',lw=1,ls='--');axs[3,col].set_xlabel('Time after warning (min)')
 for ax in axs[:,col]:ax.grid(alpha=.2)
for ax,label in zip(axs[:,0],('Affected unit output (MW)','Water loss (m³/s)','Water above boundary (m³)','Estimated AAT (min)')):ax.set_ylabel(label)
axs[0,0].legend(fontsize=12.5,loc='upper right');fig.savefig(R/'结果/水量缓冲_降载机制对照.png',dpi=200);plt.close(fig)

j=json.loads((R/'结果/预警执行延迟敏感性.json').read_text())['cases'];fig,axs=plt.subplots(1,2,figsize=(12,4.5),constrained_layout=True)
for col,(case,v) in enumerate(j.items()):
 ax=axs[col];rr=v['results'];sol=[e for e in rr if e['static'] is not None and e['dynamic'] is not None]
 for key,lab,color in [('static','SPD','#AD762F'),('dynamic','DPD','#203758')]:ax.plot([x['delay_s']/60 for x in sol],[x[key]['ens'] for x in sol],marker='s' if lab=='SPD' else 'o',label=lab,color=color,ls='--' if lab=='SPD' else '-')
 ax.axhline(v['passive']['ens_mwh'],color='#687581',ls='--',label='PR reference')
 for e in rr:
  if e not in sol:ax.axvline(e['delay_s']/60,color='#B52C29',ls=':',alpha=.8)
 ax.set_title('(a)' if col==0 else '(b)',loc='left',fontweight='bold');ax.set_xlabel('Warning-to-control start delay (min)');ax.set_ylabel('ENS (MWh)');ax.grid(alpha=.2);ax.legend()
fig.savefig(R/'结果/预警执行延迟敏感性.png',dpi=220);plt.close(fig)

j=json.loads((R/'结果/冷端参数敏感性_27000秒/汇总.json').read_text())['cases'];fig,axs=plt.subplots(2,3,figsize=(13.6,7.8),constrained_layout=True)
for row,(case,entries) in enumerate(j.items()):
 base=next(e for e in entries if e['factor']=='baseline')
 for col,factor in enumerate(['area','CoC','tau_c']):
  ax=axs[row,col];r=sorted([e for e in entries if e['factor']==factor]+[base],key=lambda e: 4 if e['factor']=='baseline' and factor=='CoC' else e['setting'])
  x=[4 if e['factor']=='baseline' and factor=='CoC' else e['setting'] for e in r]
  if col<2:
   for name,color in [('PA','#687581'),('SP','#AD762F'),('DP','#203758')]:
    y=[e['passive']['ens_mwh'] if name=='PA' else e['active']['static' if name=='SP' else 'dynamic']['ens'] for e in r];ax.plot(x,y,marker={'PA':'^','SP':'s','DP':'o'}[name],ls={'PA':':','SP':'--','DP':'-'}[name],color=color,label={'PA':'PR','SP':'SPD','DP':'DPD'}[name])
   ax.set_ylabel('ENS (MWh)');ax.legend(fontsize=12.5)
  else:ax.plot(x,[e['physical']['boundary_to_trip_s'] for e in r],'-o',color='#203758');ax.set_ylabel('Boundary-to-trip lag (s)')
  ax.set_title(f"({'a' if row==0 else 'b'}{col+1})",loc='left',fontweight='bold');ax.set_xlabel(['Area / baseline','CoC proxy',r'$\tau_c$ / baseline'][col]);ax.grid(alpha=.2)
fig.savefig(R/'结果/冷端参数敏感性_27000秒/结果概览.png',dpi=220);plt.close(fig)
print('Updated supplementary figures from existing JSON only.')
