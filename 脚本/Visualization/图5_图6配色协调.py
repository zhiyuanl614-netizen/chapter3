import json,lzma,numpy as np,matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from pathlib import Path
root=Path('/home/user/EW_Research');paths=['结果/IEEE30_DCOPF/ieee30_selected_run.json.xz','结果/Shelby_County_DCOPF/shelby_county_selected_run.json.xz'];cases=[json.load(lzma.open(root/p,'rt')) for p in paths]
plt.rcParams.update({'font.family':'Times New Roman','font.size':9,'axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(8.7,11.5));gs=fig.add_gridspec(3,2,left=.115,right=.97,top=.92,bottom=.10,wspace=.31,hspace=.52);keys=['passive','static','dynamic'];names=['PRS','SPD','DPD']
for j,x in enumerate(cases):
 alarm=x['active']['alarm'];end=(18000-alarm)/60
 for i,k in enumerate(keys):
  ob=x['active'][k];tr=ob['trajectory'];p=np.array(tr['p_all_mw']);idx=tr['affected_index'];init=p[alarm];aff=p[alarm:,idx]-init[idx];others=p[alarm:].sum(axis=1)-p[alarm:,idx]-(sum(init)-init[idx]);t=np.arange(len(aff))/60
  sub=gs[i,j].subgridspec(2,1,height_ratios=[2.45,.73],hspace=.13);ax=fig.add_subplot(sub[0]);lo=fig.add_subplot(sub[1],sharex=ax)
  ax.fill_between(t,0,others,color='#315c78',linewidth=0);ax.fill_between(t,0,aff,color='#37786d',linewidth=0);ax.axhline(0,color='#303a3d',lw=.9)
  ybound=70 if j==0 else 350; ax.set_ylim(-ybound,ybound);ax.set_yticks([-ybound,0,ybound]);ax.grid(axis='y',alpha=.18);ax.set_xlim(0,end);ax.tick_params(labelbottom=False);ax.set_ylabel('Output change (MW)')
  sd=np.asarray(tr['load_shed_mw']);st=np.asarray(tr['shed_time_s']);use=(st>=alarm)&(st<18000);tt=(st[use]-alarm)/60;v=sd[use];lo.fill_between(tt,0,v,color='#ca9846',alpha=1);lo.plot(tt,v,color='#a57530',lw=.8);peak=ob['peak'];lo.set_ylim(0,peak*1.25 if peak>1e-7 else 1);lo.set_yticks([0,round(peak,2)] if peak>1e-7 else [0]);lo.set_xticks([q for q in [0,30,60,90] if q<=end]);lo.set_xlabel('Time after warning (min)');lo.set_ylabel('Unmet (MW)',fontsize=9)
  ax.yaxis.set_label_coords(-0.17,0.5)
  lo.yaxis.set_label_coords(-0.17,0.5)
  ax.tick_params(axis='both',labelsize=9)
  lo.tick_params(axis='both',labelsize=9)
  lo.xaxis.label.set_size(9)
  ax.text(0,1.18,f'({chr(97+j)}{i+1})  {names[i]}',transform=ax.transAxes,ha='left',va='bottom',fontweight='bold',fontsize=10,clip_on=False)
  aat=x['active']['aet']/60
  trans=ax.get_xaxis_transform()
  ax.annotate('',xy=(aat,1.045),xytext=(0,1.045),xycoords=trans,textcoords=trans,arrowprops={'arrowstyle':'<->','color':'#304f63','lw':1},annotation_clip=False)
  ax.text(aat/2,1.065,f'AAT: {aat:.2f} min',transform=trans,ha='center',va='bottom',fontsize=7,color='#304f63',clip_on=False)
  if i==0:ax.set_title(['IEEE 30-bus','Shelby County'][j],fontsize=11,fontweight='bold',pad=43)
fig.legend(handles=[Patch(facecolor='#315c78',label='Other-unit increase'),Patch(facecolor='#37786d',label='Affected-unit change'),Patch(facecolor='#ca9846',label='Unmet power')],loc='lower center',bbox_to_anchor=(.5,.025),ncol=3,frameon=False,fontsize=8,columnspacing=1.5)
out=Path('/tmp/figure5_bluegreen.png');fig.savefig(out,dpi=300,facecolor='white');fig.savefig(root/'图片/期刊投稿图件_20261127/Figure_5.tif',dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});print(out)
