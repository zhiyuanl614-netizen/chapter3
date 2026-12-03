from pathlib import Path
import sys,json,lzma,inspect,re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
P=Path(__file__).resolve().parent;ROOT=P.parents[1];sys.path.insert(0,str(P));import Visualization_Core as core
OUT=Path('/tmp/ew_fig_unify');OUT.mkdir(exist_ok=True)
def load_cases():
 out={}
 for name,folder,fn,rated in [('IEEE30','IEEE30_DCOPF','ieee30_selected_run.json.xz',80),('Shelby County','Shelby_County_DCOPF','shelby_county_selected_run.json.xz',344.86486)]:
  run=json.load(lzma.open(ROOT/'结果'/folder/fn,'rt'));selection=json.loads((ROOT/'结果'/(folder+'_Pareto')/'selection_results.json').read_text());active=run['active'];pas=active['passive'];tr=pas['trajectory'];t=np.asarray(tr['time_s']);v=np.asarray(tr['water_level_m']);j=np.flatnonzero(v<=1)[0];low=float(t[j-1]+(1-v[j-1])*(t[j]-t[j-1])/(v[j]-v[j-1]));trip=float(pas['trip']);out[name]={'run':run,'selection':selection,'active':active,'passive':pas,'passive_tr':tr,'low_s':low,'trip_s':trip,'pressure_lag_s':trip-low,'spec':{'p_rated_mw':rated}}
 return out
def style():plt.rcParams.update({'font.family':'Times New Roman','font.size':9,'axes.labelsize':9,'xtick.labelsize':9,'ytick.labelsize':9,'text.color':'black','axes.labelcolor':'black','xtick.color':'black','ytick.color':'black','axes.edgecolor':'black','axes.spines.top':False,'axes.spines.right':False})
core.load_cases=load_cases;core.set_style=style
# Current Fig 5 uses black case headings, DejaVu Serif and 9 pt axes.
style()
s=(P/'图3时序热力图优化.py').read_text();s=s.replace("plt.rcParams.update({'font.size':12,'text.color':'#263c4b','xtick.labelsize':11,'axes.labelsize':11.5})","plt.rcParams.update({'font.size':9,'text.color':'black','xtick.labelsize':9,'ytick.labelsize':9,'axes.labelsize':9})")
s=s.replace("figsize=(12.8,10.2)","figsize=(10.8,11.1)").replace("'(a)  IEEE 30-bus',fontsize=15,fontweight='bold',color='#294A6C'","'IEEE 30-bus',fontsize=11,fontweight='bold',color='black'").replace("'(b)  Shelby County',fontsize=15,fontweight='bold',color='#467E72'","'Shelby County',fontsize=11,fontweight='bold',color='black'")
s=s.replace("fig.text(.205,.965,'IEEE 30-bus'","fig.text(.205+.267/2,.965,'IEEE 30-bus'").replace("fig.text(.50,.965,'Shelby County'","fig.text(.50+.267/2,.965,'Shelby County'").replace("'IEEE 30-bus',fontsize=11,fontweight='bold',color='black')","'IEEE 30-bus',fontsize=11,fontweight='bold',color='black',ha='center')").replace("'Shelby County',fontsize=11,fontweight='bold',color='black')","'Shelby County',fontsize=11,fontweight='bold',color='black',ha='center')")
s=s.replace("fontsize=13,fontweight='bold',color='#294A6C'","fontsize=10,fontweight='bold',color='black'").replace("fontsize=11.5,fontweight='bold'","fontsize=9,fontweight='bold'").replace("fontsize=11,ha='left'","fontsize=9,ha='left'").replace("colors='#516271'","colors='black'").replace('labelpad=2,fontsize=11','labelpad=2,fontsize=9').replace("fontsize=11,fontweight='bold',color='black'","fontsize=10,fontweight='bold',color='black'")
s=s.replace("fontsize=12,fontweight='bold'","fontsize=10,fontweight='bold'").replace('labelsize=9.5','labelsize=9').replace('fontsize=9.5','fontsize=9').replace("fontsize=9,color='#B64F48',ha='left'","fontsize=9,color='black',ha='left'").replace('frameon=False,fontsize=11','frameon=False,fontsize=9')
s=s.replace("out=ROOT/'图片/Figure3_时序热力图_最终工作版.png';fig.savefig(out,dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.12);plt.close(fig);print(out)","out=OUT/'Fig3.png';fig.savefig(out,dpi=300,facecolor='white',bbox_inches='tight',pad_inches=.14);fig.savefig(OUT/'Fig3.tif',dpi=600,facecolor='white',bbox_inches='tight',pad_inches=.14,pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)")
exec(compile(s,str(P/'图3时序热力图优化.py'),'exec'),{'__file__':str(P/'图3时序热力图优化.py'),'__name__':'__main__','OUT':OUT})
# Fig 6 with same data, inset scales, black labels, and case headings, no change to data palette.
s=(P/'图6供电结果优化.py').read_text().replace("colors=['#778995','#C18A43','#477F73']","colors=['#315C78','#CA9846','#37786D']").replace("labels=['PR','SPD','DPD']","labels=['PRS','SPD','DPD']").replace("plt.rcParams.update({'font.size':10,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':10,'text.color':'#202C3B','axes.edgecolor':'black'})","plt.rcParams.update({'font.size':9,'axes.labelsize':9,'xtick.labelsize':9,'ytick.labelsize':9,'text.color':'black','axes.edgecolor':'black'})").replace("ink='#243847'","ink='black'").replace('figsize=(10.8,7.5)','figsize=(8.7,6.3)').replace("fontsize=12,fontweight='bold',color='black'","fontsize=10,fontweight='bold',color='black'").replace("fontsize=12, fontweight='bold', color=ink","fontsize=11, fontweight='bold', color=ink").replace('fontsize=9.5,color=ink','fontsize=9,color=ink')
s=s.replace("out=ROOT/'图片/Figure6_供电结果_局部放大_草图.png';fig.savefig(out,dpi=350,facecolor='white');plt.close(fig);print(out)","out=OUT/'Fig6.png';fig.savefig(out,dpi=300,facecolor='white');fig.savefig(OUT/'Fig6.tif',dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)")
exec(compile(s,str(P/'图6供电结果优化.py'),'exec'),{'__file__':str(P/'图6供电结果优化.py'),'__name__':'__main__','OUT':OUT})
# Reuse validated Fig 7 selection plotting, changing typography and labels only.
core.IEEE='#315C78';core.SHELBY='#CA9846';core.PA='#315C78';core.SP='#CA9846';core.DP='#37786D';core.GOLD='#CA9846';core.RED='#B35047';core.INK='black';core.STRATEGIES=[('passive','PRS',core.PA),('static','SPD',core.SP),('dynamic','DPD',core.DP)]
def save(fig,stem):
 fig.savefig(OUT/'Fig7.png',dpi=300,facecolor='white');fig.savefig(OUT/'Fig7.tif',dpi=600,facecolor='white',pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)
core.save_pair=save
s=inspect.getsource(core.redraw_fig7).replace('ENS reduction relative to PR (%)','ENS reduction relative to PRS (%)').replace('figsize=(2831/400,3523/400)','figsize=(8.7,11.5)').replace('fontsize=9,fontweight=\'bold\',color=INK','fontsize=11,fontweight=\'bold\',color=INK')
# Panel tags match Figure 5 and are placed outside the plot.
s=s.replace("for row,ax in enumerate(axs[:,col],1): panel_tag(ax, f'({letter}{row})')","for row,ax in enumerate(axs[:,col],1): ax.set_title(f'({letter}{row})',loc='left',fontsize=10,fontweight='bold',color='black',pad=5)")
exec(s,core.__dict__);core.redraw_fig7(load_cases())
print('previews in',OUT)
