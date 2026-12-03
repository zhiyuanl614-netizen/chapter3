#!/usr/bin/env python3
"""Service outcomes from stored results, with consistent main axes and small-value insets."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import MultipleLocator,FormatStrFormatter
import Visualization_Core as core
ROOT=Path(__file__).resolve().parents[2];data=core.load_cases();core.set_style()
plt.rcParams.update({'font.size':10,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':10,'text.color':'#202C3B','axes.edgecolor':'black'})
colors=['#778995','#C18A43','#477F73'];labels=['PR','SPD','DPD'];keys=['passive','static','dynamic'];ink='#243847'
fig,axes=plt.subplots(2,2,figsize=(10.8,7.5));fig.subplots_adjust(left=.09,right=.975,top=.92,bottom=.105,wspace=.30,hspace=.44)
for col,(case,d) in enumerate(data.items()):
 for row,(metric,unit,main_max,step,zoom_max,zoom_step) in enumerate([('peak','Peak unmet power (MW)',365,100,30,10),('ens','Cumulative ENS (MWh)',72,20,1.4,.5)]):
  ax=axes[row,col];vals=np.array([float(d['active'][k][metric]) for k in keys]);ys=np.array([2.,1.,0.]);ax.set_xlim(0,main_max);ax.set_ylim(-.48,2.48)
  ax.barh(ys,vals,height=.50,color=colors,edgecolor='white',linewidth=.5,zorder=3)
  for y,v in zip(ys,vals):
   text='≈0' if abs(v)<1e-6 else f'{v:.3f}'
   ax.annotate(text,(max(v,0),y),xytext=(5,0),textcoords='offset points',ha='left',va='center',fontsize=9.5,color=ink,zorder=6)
  ax.set_yticks(ys,labels);ax.set_xlabel(unit,labelpad=5);ax.xaxis.set_major_locator(MultipleLocator(step));ax.tick_params(axis='both',direction='out',length=3,width=.8,pad=4)
  ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
  for sp in ('left','bottom'):ax.spines[sp].set_color('black');ax.spines[sp].set_linewidth(.9);ax.spines[sp].set_zorder(20)
  ax.grid(axis='x',color='#E4EBEB',lw=.55,zorder=0);ax.set_axisbelow(True)
  ax.set_title(f"({'a' if col==0 else 'b'}{row+1})",loc='left',fontsize=12,fontweight='bold',color='black',pad=5)
  # Insets only show SPD and DPD; no clipping or broken axis in the main chart.
  z=ax.inset_axes([.58,.10,.385,.40],zorder=8);z.set_facecolor('#F9FBFA');z.set_xlim(0,zoom_max);z.set_ylim(-.55,1.55)
  z.barh([1,0],vals[1:],height=.38,color=colors[1:],edgecolor='white',linewidth=.45,zorder=3)
  for y,v in zip([1,0],vals[1:]):
   text='≈0' if abs(v)<1e-6 else f'{v:.3f}'
   z.annotate(text,(max(v,0),y),xytext=(3,0),textcoords='offset points',ha='left',va='center',fontsize=7.5,color=ink,zorder=5)
  z.set_yticks([1,0],['SPD','DPD']);z.xaxis.set_major_locator(MultipleLocator(zoom_step));z.xaxis.set_major_formatter(FormatStrFormatter('%g'));z.tick_params(axis='both',labelsize=7,length=2,pad=2,width=.6)
  z.grid(axis='x',color='#DFE8E6',lw=.5,zorder=0);z.set_axisbelow(True)
  for sp in z.spines.values():sp.set_color('#AEBEBA');sp.set_linewidth(.6)
  z.set_title('SPD / DPD detail (MW)' if metric=='peak' else 'SPD / DPD detail (MWh)',fontsize=7.5,loc='left',color=ink,pad=2)
# Identify the cases above both metric rows.
for col, title in enumerate(('IEEE 30-bus', 'Shelby County')):
 bounds=axes[0,col].get_position()
 fig.text((bounds.x0+bounds.x1)/2, .985, title, ha='center', va='top', fontsize=12, fontweight='bold', color=ink)
out=ROOT/'图片/Figure6_供电结果_局部放大_草图.png';fig.savefig(out,dpi=350,facecolor='white');plt.close(fig);print(out)
