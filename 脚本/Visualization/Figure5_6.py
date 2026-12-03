#!/usr/bin/env python3
"""拟用图5和图6：读取既有结果绘图，不运行实验，也不修改手稿。"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.text import Text
from Visualization_Core import load_cases,set_style,clean_ax,panel_tag,STRATEGIES,INK,SPINE

ROOT=Path(__file__).resolve().parents[2];data=load_cases();set_style()
fig=plt.figure(figsize=(2831/400,3500/400),facecolor='white')
gs=fig.add_gridspec(4,3,left=.125,right=.985,top=.965,bottom=.075,hspace=.40,wspace=.40)
axs=[[fig.add_subplot(gs[r,c]) for c in range(3)] for r in range(4)]
span=max((np.asarray(d['active'][k]['trajectory']['power_time_s'],float).max()-float(d['active']['alarm']))/60 for d in data.values() for k,_,_ in STRATEGIES)
for case,(name,d) in enumerate(data.items()):
 a=d['active'];alarm=float(a['alarm']);ptr=a['passive']['trajectory'];p0=float(np.asarray(ptr['p_all_mw'],float)[0,int(ptr['affected_index'])]);demand=float(ptr['demand_mw'])
 vals=[]
 for key,_,_ in STRATEGIES:
  tr=a[key]['trajectory'];pm=np.asarray(tr['p_all_mw'],float);affected=pm[:,int(tr['affected_index'])];tot=pm.sum(axis=1);vals.extend([float((tot-affected).min()),float(tot.min()),float(tot.max())])
 lo=min(vals+[demand]);hi=max(vals+[demand]);pad=(hi-lo)*.09
 for j,(key,label,color) in enumerate(STRATEGIES):
  tr=a[key]['trajectory'];pm=np.asarray(tr['p_all_mw'],float);affected=pm[:,int(tr['affected_index'])];total=pm.sum(axis=1);healthy=total-affected;x=(np.asarray(tr['power_time_s'],float)-alarm)/60;mask=x>=0
  ax=axs[2*case][j];ax.plot(x[mask],affected[mask]/p0,color=color,lw=1.8,zorder=3);ax.axhline(float(ptr['pmin_mw'])/p0,color=INK,ls=':',lw=.9);panel_tag(ax,f"({'a' if case==0 else 'b'}{j+1})");ax.set_ylim(-.045,1.05)
  ax.legend(handles=[Line2D([0],[0],color=color,lw=1.8,label='Affected'),Line2D([0],[0],color=INK,lw=.9,ls=':',label='Minimum')],loc='upper right',frameon=True,facecolor='white',edgecolor='none',framealpha=.94,fontsize=7,handlelength=1.2,handletextpad=.4,borderpad=.2,labelspacing=.15)
  ax=axs[2*case+1][j];ax.plot(x[mask],total[mask],color=color,lw=1.8,zorder=3);ax.plot(x[mask],healthy[mask],color=color,lw=1.3,ls='--',zorder=2);ax.axhline(demand,color=INK,lw=1,ls=(0,(2,2)),zorder=1);panel_tag(ax,f"({'a' if case==0 else 'b'}{j+4})");ax.set_ylim(lo-pad,hi+pad)
  ax.legend(handles=[Line2D([0],[0],color=color,lw=1.8,label='Total'),Line2D([0],[0],color=color,lw=1.3,ls='--',label='Healthy'),Line2D([0],[0],color=INK,lw=1,ls=(0,(2,2)),label='Demand')],loc='lower right',frameon=True,facecolor='white',edgecolor='none',framealpha=.94,fontsize=7,handlelength=1.2,handletextpad=.4,borderpad=.2,labelspacing=.15)
  for row in (2*case,2*case+1):
   ax=axs[row][j];clean_ax(ax,'both');ax.set_xlim(0,span);ax.set_xticks(np.arange(0,span+1,60));ax.set_xlabel('Time after warning (min)',labelpad=2)
   if j==0:ax.set_ylabel(r'$P_F/P_0$' if row%2==0 else 'Power (MW)')
for obj in fig.findobj(match=Text):
 if obj.get_text():obj.set_fontsize(obj.get_fontsize()*1.22)
out=ROOT/'图片'/'Figure5_dispatch_trajectories.png';fig.savefig(out,dpi=400,facecolor='white');plt.close(fig);print(out)

fig=plt.figure(figsize=(2831/400,1800/400),facecolor='white');gs=fig.add_gridspec(2,2,left=.135,right=.985,top=.95,bottom=.15,hspace=.38,wspace=.30)
metric_scale={m:max(float(d['active'][k][m]) for d in data.values() for k,_,_ in STRATEGIES) for m in ('peak','ens')}
for case,(name,d) in enumerate(data.items()):
 a=d['active']
 for row,(metric,unit) in enumerate([('peak','Peak unserved power (MW)'),('ens','Cumulative ENS (MWh)')]):
  ax=fig.add_subplot(gs[row,case]);panel_tag(ax,f"({'a' if case==0 else 'b'}{1+row})")
  vals=np.array([float(a[k][metric]) for k,_,_ in STRATEGIES]);ys=np.array([2,1,0]);xmax=max(float(metric_scale[metric])*1.42,1e-7)
  ax.barh(ys,vals,height=.52,color=[c for _,_,c in STRATEGIES],edgecolor='white',linewidth=.55,zorder=3)
  for yi,(_,_,color),v in zip(ys,STRATEGIES,vals):
   if v<1e-6:ax.scatter([0],[yi],s=15,marker='o',color=color,edgecolors='white',linewidths=.45,zorder=4)
   ax.text(xmax*.045 if v<1e-6 else float(v)+xmax*.025,float(yi),'<0.000001' if v<1e-6 else f'{v:.2f}',ha='left',va='center',fontsize=7,color=INK,clip_on=False,zorder=5)
  ax.set_yticks(ys,[label for _,label,_ in STRATEGIES]);ax.set_xlim(0,xmax);ax.set_xlabel(unit,labelpad=2);ax.grid(False);ax.spines['left'].set_visible(True);ax.spines['left'].set_color('black');ax.spines['left'].set_linewidth(.8);ax.spines['left'].set_zorder(20);ax.tick_params(axis='y',length=2.6,width=.7,pad=4,color='black',labelcolor='black',direction='out');ax.spines['bottom'].set_color('black');ax.spines['bottom'].set_linewidth(.8);ax.tick_params(axis='x',length=2.6,width=.7,color='black',labelcolor='black',direction='out')
  for tick in ax.get_yticklabels():tick.set_color('black');tick.set_fontweight('bold')
for obj in fig.findobj(match=Text):
 if obj.get_text():obj.set_fontsize(obj.get_fontsize()*1.22)
out=ROOT/'图片'/'Figure6_service_outcomes.png';fig.savefig(out,dpi=400,facecolor='white');plt.close(fig);print(out)
