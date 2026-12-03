#!/usr/bin/env python3
"""拟用图5和图6：读取既有结果绘图，不运行实验，也不修改手稿。"""
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.text import Text
from Visualization_Core import load_cases,set_style,clean_ax,panel_tag,STRATEGIES,INK,SPINE

ROOT=Path('/home/user/EW_Research');data=load_cases();set_style();STRATEGIES=[('passive','PR','#778995'),('static','SPD','#C18A43'),('dynamic','DPD','#477F73')]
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
  ax.legend(handles=[Line2D([0],[0],color=color,lw=1.8,label='Affected'),Line2D([0],[0],color=INK,lw=.9,ls=':',label=r'Diagnostic $P_{\min}$')],loc='upper right',frameon=True,facecolor='white',edgecolor='none',framealpha=.94,fontsize=7,handlelength=1.2,handletextpad=.4,borderpad=.2,labelspacing=.15)
  ax=axs[2*case+1][j];ax.plot(x[mask],total[mask],color=color,lw=1.8,zorder=3);ax.plot(x[mask],healthy[mask],color=color,lw=1.3,ls='--',zorder=2);ax.axhline(demand,color=INK,lw=1,ls=(0,(2,2)),zorder=1);panel_tag(ax,f"({'a' if case==0 else 'b'}{j+4})");ax.set_ylim(lo-pad,hi+pad)
  ax.legend(handles=[Line2D([0],[0],color=color,lw=1.8,label='Total'),Line2D([0],[0],color=color,lw=1.3,ls='--',label='Healthy'),Line2D([0],[0],color=INK,lw=1,ls=(0,(2,2)),label='Demand')],loc='lower right',frameon=True,facecolor='white',edgecolor='none',framealpha=.94,fontsize=7,handlelength=1.2,handletextpad=.4,borderpad=.2,labelspacing=.15)
  for row in (2*case,2*case+1):
   ax=axs[row][j];clean_ax(ax,'both');ax.set_xlim(0,span);ax.set_xticks(np.arange(0,span+1,60));ax.set_xlabel('Time after warning (min)',labelpad=2)
   if j==0:ax.set_ylabel(r'$P_F/P_0$' if row%2==0 else 'Power (MW)')
for obj in fig.findobj(match=Text):
 if obj.get_text():obj.set_fontsize(obj.get_fontsize()*1.22)
out=ROOT/'图片'/'FigureS4_原图5轨迹_协调配色.png';fig.savefig(out,dpi=400,facecolor='white');plt.close(fig);print(out)

