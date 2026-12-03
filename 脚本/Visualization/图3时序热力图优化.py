#!/usr/bin/env python3
"""Candidate Fig.3: temporal state strips + event table, using existing PR traces."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
import Visualization_Core as core
ROOT=Path(__file__).resolve().parents[2]; data=core.load_cases(); core.set_style()
plt.rcParams.update({'font.size':12,'text.color':'#263c4b','xtick.labelsize':11,'axes.labelsize':11.5})
cmaps=[LinearSegmentedColormap.from_list('bluewater',['#f0f6f8','#9cbecb','#315c78']),LinearSegmentedColormap.from_list('tealflow',['#eff6f3','#98c3b3','#37786d']),LinearSegmentedColormap.from_list('inlet',['#f6f8f5','#b4cec4','#548d80']),LinearSegmentedColormap.from_list('sat',['#f7f4ec','#e7bd77','#bb7052']),LinearSegmentedColormap.from_list('pressure',['#eff4f3','#debd84','#b35047']),LinearSegmentedColormap.from_list('power',['#f0f4f5','#a5c3ca','#315c78'])]
items=[('Basin water level',r'$h_{\mathrm{basin}}$ (m)','water_level_m',(0.95,3.5),'full'),('Circulating flow',r'$Q_{\mathrm{cw}}/Q_{\mathrm{design}}$','qcw_frac',(0,1),'full'),('Flow near boundary',r'$Q_{\mathrm{cw}}/Q_{\mathrm{design}}$','qcw_frac',(0,1),'zoom'),('Inlet temperature',r'$T_{\mathrm{in}}$ (°C)','tin_c',(22,26),'zoom'),('Saturation temperature',r'$T_{\mathrm{sat}}$ (°C)','tsat_c',(35,55),'zoom'),('Condenser backpressure',r'$p_b$ (kPa(a))','pb_kpa',(6,15.1),'zoom'),('Generator output',r'$P/P_{\mathrm{rated}}$','p_mw',(0,1),'zoom')]
fig=plt.figure(figsize=(12.8,10.2));fig.patch.set_facecolor('white')
# Two equal case columns. The y placement of the divider explicitly separates different time origins.
lefts=[.205,.50]; width=.267; scale_x=.82; scale_w=.115
fig.text(.205,.965,'(a)  IEEE 30-bus',fontsize=15,fontweight='bold',color='#294A6C')
fig.text(.50,.965,'(b)  Shelby County',fontsize=15,fontweight='bold',color='#467E72')
fig.text(.82,.965,'Physical value',fontsize=12,fontweight='bold')
y_positions=[.850,.775,.696,.530,.455,.380,.305];height=.038
fig.text(.025,.915,'I   Water inventory and circulating flow',fontsize=13,fontweight='bold',color='#294A6C')
fig.text(.025,.625,'II   Thermal response and output near the boundary',fontsize=13,fontweight='bold',color='#294A6C')
case_names=list(data)
cmaps.insert(2, cmaps[1])
for r,(label,unit,key,(vmin,vmax),period) in enumerate(items):
 y=y_positions[r];fig.text(.025,y+height*.62,label,fontsize=11.5,fontweight='bold',ha='left',va='center');fig.text(.025,y+height*.11,unit,fontsize=11,ha='left',va='center')
 for col,name in enumerate(case_names):
  d=data[name];tr=d['passive_tr'];t=np.asarray(tr['time_s'],float);v=np.asarray(tr[key],float)
  if key=='p_mw':v=v/d['spec']['p_rated_mw']
  x0,x1=(0,6) if period=='full' else (-4,4.5)
  x=np.linspace(x0,x1,2200);abstime=x*3600 if period=='full' else x*60+d['low_s']
  if key=='p_mw':
   idx=np.searchsorted(t,abstime,side='right')-1; values=v[np.clip(idx,0,len(v)-1)]
  else: values=np.interp(abstime,t,v)
  values=np.ma.masked_where((abstime<t[0]) | (abstime>t[-1]),values)
  ax=fig.add_axes([lefts[col],y,width,height],facecolor='#E8ECEB')
  ax.imshow(values[None,:],extent=(x0,x1,0,1),aspect='auto',origin='lower',interpolation='nearest',cmap=cmaps[r],vmin=vmin,vmax=vmax)
  cross=d['low_s']/3600 if period=='full' else 0; trip=d['trip_s']/3600 if period=='full' else (d['trip_s']-d['low_s'])/60
  # Timeline event markers, colored with a thin dark underlay for contrast over all strips.
  for event,color in [(cross,'#CA9846'),(trip,'#B64F48')]:
   ax.axvline(event,color='white',lw=2.0,alpha=.9);ax.axvline(event,color=color,lw=1.1,ls=(0,(3,2)))
  ax.set_yticks([]);ax.set_xlim(x0,x1);ax.tick_params(axis='x',length=2,pad=2,colors='#516271');
  for spine in ax.spines.values():spine.set_visible(False)
  ax.set_xticks([0,1,2,3,4,5,6] if period=='full' else [-4,-2,0,2,4]);ax.set_xlabel(('Time after interruption (h)' if period=='full' else 'Time relative to low-water boundary (min)') if r in (1,2,6) else '',labelpad=2,fontsize=11)
  fig.text(lefts[col],y+height+.005,f"({'a' if col == 0 else 'b'}{r+1})",fontsize=11,fontweight='bold',color='black',ha='left',va='bottom')
 cax=fig.add_axes([scale_x,y+.006,scale_w,.014]);cb=fig.colorbar(ScalarMappable(norm=Normalize(vmin,vmax),cmap=cmaps[r]),cax=cax,orientation='horizontal',ticks=[vmin,vmax]);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=9.5,length=0,pad=1)
 if key=='pb_kpa': fig.text(scale_x,y+.033,'Trip threshold: 15 kPa(a)',fontsize=9.5,color='#B64F48',ha='left',va='bottom')
# Shared marker key and distinction between observed values and missing period
legend=[Line2D([],[],color='#CA9846',lw=1.6,ls='--',label='1.0-m boundary'),Line2D([],[],color='#B64F48',lw=1.6,ls='--',label='Protection trip'),Patch(facecolor='#E8ECEB',label='No simulated data')]
fig.legend(handles=legend,loc='upper center',bbox_to_anchor=(.57,.255),ncol=3,frameon=False,fontsize=11,columnspacing=2)
out=ROOT/'图片/Figure3_时序热力图_最终工作版.png';fig.savefig(out,dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.12);plt.close(fig);print(out)
