#!/usr/bin/env python3
"""Fig.5 candidate: stacked generation and affected-unit state; reads saved runs only."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.cm import ScalarMappable
import Visualization_Core as core
ROOT=Path(__file__).resolve().parents[2];data=core.load_cases();core.set_style()
plt.rcParams.update({'font.size':12.5,'axes.labelsize':12.5,'xtick.labelsize':11,'ytick.labelsize':11})
other='#789F99';affected='#D5A562';short='#B45A51';ink='#243847';grid='#E7ECEC';missing='#E6EAEB';cmap=LinearSegmentedColormap.from_list('unit_power',['#F6F8F8','#A8CBD0','#315A79'])
fig=plt.figure(figsize=(14.0,10.6),facecolor='white');outer=fig.add_gridspec(2,3,left=.085,right=.985,top=.94,bottom=.13,wspace=.25,hspace=.32)
span=max((np.asarray(d['active'][k]['trajectory']['power_time_s'],float).max()-float(d['active']['alarm']))/60 for d in data.values() for k,_,_ in core.STRATEGIES)
handles=[Patch(facecolor=other,label='Other generators'),Patch(facecolor=affected,label='Affected generator'),Patch(facecolor='#F6DDDA',edgecolor=short,hatch='///',label='Unmet power'),Line2D([],[],color=ink,ls=(0,(2,2)),lw=1,label='Demand')]
for case,(name,d) in enumerate(data.items()):
 a=d['active'];alarm=float(a['alarm']);ptr=a['passive']['trajectory'];p0=float(np.asarray(ptr['p_all_mw'],float)[0,int(ptr['affected_index'])]);pmin=float(ptr['pmin_mw']);demand=float(ptr['demand_mw'])
 for j,(key,_,_) in enumerate(core.STRATEGIES):
  nested=outer[case,j].subgridspec(3,1,height_ratios=[.16,.78,.26],hspace=.13); strip=fig.add_subplot(nested[0]);ax=fig.add_subplot(nested[1],sharex=strip);gap=fig.add_subplot(nested[2],sharex=strip)
  tr=a[key]['trajectory'];p=np.asarray(tr['p_all_mw'],float);t=(np.asarray(tr['power_time_s'],float)-alarm)/60;mask=t>=0;t=t[mask];p=p[mask];paff=p[:,int(tr['affected_index'])];total=p.sum(axis=1);healthy=total-paff;ratio=paff/p0
  idx=np.asarray(tr['power_time_s'],float)[mask];
  # Strip represents sampled P_F/P_0; thin ochre band above marks 0<P_F<P_min, not on/off state.
  strip.imshow(ratio[None,:],origin='lower',extent=(t[0],t[-1],0,.76),cmap=cmap,vmin=0,vmax=1,interpolation='nearest',aspect='auto')
  isbelow=(paff>1e-7)&(paff<pmin-1e-7)
  strip.fill_between(t,.81,1.0,where=isbelow,step='post',color='#B78639',lw=0)
  if t[-1]<span:
   strip.axvspan(t[-1],span,facecolor=missing,zorder=0);ax.axvspan(t[-1],span,facecolor=missing,zorder=0);gap.axvspan(t[-1],span,facecolor=missing,zorder=0)
  strip.set_xlim(0,span);strip.set_ylim(0,1);strip.set_yticks([]);strip.tick_params(axis='x',bottom=False,labelbottom=False)
  for sp in strip.spines.values():sp.set_visible(False)
  strip.set_title(f"({'a' if case==0 else 'b'}{j+1})",loc='left',fontsize=13,fontweight='bold',color='black',pad=3)
  ax.fill_between(t,0,healthy,color=other,linewidth=0,zorder=2)
  ax.fill_between(t,healthy,total,color=affected,linewidth=0,zorder=3)
  deficit=np.maximum(demand-total,0);where=deficit>1e-7
  ax.fill_between(t,total,demand,where=where,facecolor='#F6DDDA',edgecolor=short,hatch='///',linewidth=0,zorder=4)
  ax.axhline(demand,color=ink,lw=1,ls=(0,(2,2)),zorder=5)
  ax.set_xlim(0,span);ax.set_ylim(0,demand*1.24);ax.set_xticks([0,30,60,90]);ax.tick_params(axis='x',bottom=False,labelbottom=False)
  ax.set_ylabel('Power (MW)' if j==0 else '')
  core.clean_ax(ax,'y');ax.grid(axis='y',color=grid,lw=.6);ax.tick_params(axis='both',labelsize=11)
  ax.legend(handles=handles,loc='upper right',ncol=2,fontsize=9.5,frameon=True,framealpha=.94,facecolor='white',edgecolor='none',handlelength=1.2,handletextpad=.35,columnspacing=.7,borderpad=.35,labelspacing=.35)
  # Local-scale mini-panel uses the recorded load-shedding series, not a rescaled bar or cropped main axis.
  ts=(np.asarray(tr['shed_time_s'],float)-alarm)/60; shed=np.asarray(tr['load_shed_mw'],float); keep=ts>=0;ts=ts[keep];shed=shed[keep];peak=float(np.max(shed))
  gap.axhline(0,color=ink,lw=.6,zorder=1)
  if peak>1e-6:
   gap.fill_between(ts,0,shed,facecolor='#EAC9C4',edgecolor=short,lw=.6,zorder=3)
   gap.set_ylim(0,peak*1.25);gap.set_yticks([0,peak],['0',f'{peak:.3g}'])
  else:
   gap.set_ylim(0,1);gap.set_yticks([0],['0']);gap.text(.97,.68,'≈0 MW',transform=gap.transAxes,ha='right',va='center',fontsize=11,color=ink)
  gap.text(.98,.94,'local scale',transform=gap.transAxes,ha='right',va='top',fontsize=11,color='#6A777F')
  gap.set_xlabel('Time after warning (min)',fontsize=11);gap.set_ylabel('Unmet\n(MW)' if j==0 else '',fontsize=10)
  gap.set_xlim(0,span);gap.set_xticks([0,30,60,90]);gap.tick_params(axis='both',labelsize=9.5,length=2,pad=2)
  for side in ('top','right'):gap.spines[side].set_visible(False)
  for side in ('bottom','left'):gap.spines[side].set_linewidth(.7)

# Strategy labels identify columns independently of the caption.
for col, strategy in enumerate(('PR', 'SPD', 'DPD')):
 bounds=outer[0,col].get_position(fig)
 fig.text((bounds.x0+bounds.x1)/2, .982, strategy, ha='center', va='top', fontsize=13, fontweight='bold', color=ink)

# One common color key, with diagnostic band and missing-data key. Not a strategy label.
cax=fig.add_axes([.24,.069,.20,.014]);cb=fig.colorbar(ScalarMappable(norm=Normalize(0,1),cmap=cmap),cax=cax,orientation='horizontal',ticks=[0,.5,1]);cb.outline.set_visible(False);cb.ax.tick_params(labelsize=10,length=2,pad=2);fig.text(.195,.076,r'$P_F/P_0$',fontsize=11,ha='right',va='center')
fig.text(.24,.030,r'Diagnostic $P_{\mathrm{min}}/P_0$: IEEE 0.525; Shelby 0.432',fontsize=10.5,color=ink)
fig.legend(handles=[Patch(facecolor='#B78639',label=r'$0<P_F<P_{\mathrm{min}}$ (diagnostic; not status)'),Patch(facecolor=missing,label='No recorded data')],loc='lower left',bbox_to_anchor=(.48,.057),ncol=2,frameon=False,fontsize=10.5)
out=ROOT/'图片/Figure5_堆叠面积与局部缺口_优化版.png';fig.savefig(out,dpi=300,facecolor='white');plt.close(fig);print(out)
