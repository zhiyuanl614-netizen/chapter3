#!/usr/bin/env python3
"""Cold-end mechanism demonstration; prescribed ramps, no grid optimization.
Replays from original t=0, same initial schedule up to selected warning; no
post-shutdown cooling. Ramps defined relative to baseline warning-time AET.
"""
from pathlib import Path
import json,importlib.util,sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
R=Path(__file__).resolve().parents[2];T=18000

def load(path,name):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m

def main():
 primary=load(R/'脚本/IEEE30/IEEE30_主程序.py','mechanism_primary');shelby=load(R/'脚本/Shelby County/Shelby_County_主程序.py','mechanism_shelby');out={};plotted={}
 for case in ('IEEE30','Shelby'):
  primary.CASE_PATH=R/('data/IEEE30/case30.m' if case=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');base=primary.load_base_module()
  if case=='Shelby':base.case_data=lambda name='shelby59',generator_cost_ratio=.2:shelby.custom_case_data(base,name,generator_cost_ratio)
  rho=.45 if case=='IEEE30' else .2;sy,m,cold,engine,_=base.case_data('ieee30' if case=='IEEE30' else 'shelby59',generator_cost_ratio=rho)
  fn=R/('结果/IEEE30_DCOPF/ieee30_selected_run.json' if case=='IEEE30' else '结果/Shelby_County_DCOPF/shelby_county_selected_run.json');j=json.loads(fn.read_text());alarm=int(j['active']['alarm']);aet=float(j['active']['aet']);vmin=float(cold.basin_vmin_m3(m));p0=float(sy.P0[sy.F]);times=np.arange(T+1,dtype=int)
  cases={'hold':None,'fast':.5,'medium':1.,'slow':2.};rows={};runs={}
  for label,mult in cases.items():
   duration=None if mult is None else int(round(mult*aet));planned=T+1 if duration is None else alarm+duration
   desired=np.full(T+1,p0) if duration is None else p0*np.maximum(0.,1.-np.maximum(times-alarm,0)/duration)
   run=base.replay(engine,m,sy,desired,planned,T);t=np.asarray(run.t_s);v=np.asarray(run.volume_m3);loss=np.asarray(run.loss_m3s);p=np.asarray(run.p_mw);pb=np.asarray(run.pb_kpa);cap=np.asarray(run.p_cap_mw)
   mask=t>=alarm;assert mask.any();idx=np.flatnonzero(mask);u=idx[0]; assert abs(t[u]-alarm)<1e-6
   cross=np.flatnonzero(v<=vmin+1e-10);cross_t=None
   if len(cross):
    z=int(cross[0]);cross_t=float(t[z]) if z==0 or v[z]==v[z-1] else float(t[z-1]+(v[z-1]-vmin)/(v[z-1]-v[z])*(t[z]-t[z-1]))
   # The tripped sample intentionally zeroes loss; exclude it from AET and physical-loss diagnostics.
   trip=None if run.t_trip_h is None else round(run.t_trip_h*3600);good=(t>=alarm)&(loss>0)&(v>vmin)&((t<trip) if trip is not None else True)
   est=np.full(len(t),np.nan);est[good]=(v[good]-vmin)/loss[good]
   t_end=float(t[-1]);pre=(len(t)-2 if trip is not None and len(t)>1 else len(t)-1)
   rows[label]={'planned_duration_s':duration,'planned_stop_s':None if duration is None else planned,'assumed_rate_MW_per_min':None if duration is None else p0*60/duration,'stop_reason':run.mechanism,'actual_stop_s':trip,'last_recorded_s':t_end,'boundary_cross_s_interpolated':cross_t,'boundary_cross_precedes_event':cross_t is not None and (trip is None or cross_t<trip-1e-9),'actual_power_at_warning_MW':float(p[u]),'warning_water_m3':float(v[u]),'warning_loss_m3_per_s':float(loss[u]),'warning_AET_s':float(est[u]),'last_pre_event_time_s':float(t[pre]),'last_pre_event_power_MW':float(p[pre]),'last_pre_event_water_m3':float(v[pre]),'last_pre_event_loss_m3_per_s':float(loss[pre]),'minimum_water_before_event_m3':float(np.min(v[:pre+1])),'capability_violation_count':int(run.notes['capability_violation_count']),'max_capability_shortfall_MW':float(run.notes['max_power_shortfall_mw'])}
   runs[label]={'time_s':t[idx].tolist(),'power_MW':p[idx].tolist(),'water_m3':v[idx].tolist(),'loss_m3_s':loss[idx].tolist(),'backpressure_kPa':pb[idx].tolist(),'capacity_MW':cap[idx].tolist(),'AET_water_s':[None if not np.isfinite(vv) else float(vv) for vv in est[idx]]}
   print(case,label,json.dumps(rows[label],ensure_ascii=False),flush=True)
  # Verify warning-time identity, and match baseline saved AET.
  for x in rows.values():
   assert abs(x['warning_water_m3']-rows['hold']['warning_water_m3'])<1e-7
   assert abs(x['warning_loss_m3_per_s']-rows['hold']['warning_loss_m3_per_s'])<1e-8
   assert abs(x['warning_AET_s']-aet)<1e-6
  out[case]={'alarm_s':alarm,'baseline_AET_s':aet,'water_boundary_m3':vmin,'p0_MW':p0,'trajectories':rows,'series':runs};plotted[case]=(alarm,vmin,runs,rows)
 dest=R/'结果/水量缓冲_降载机制对照.json';dest.write_text(json.dumps({'qualification':'Prescribed trajectories; physical replay only; ramp speeds hypothetical, no economic or grid feasibility, post-trip auxiliaries not simulated.', 'duration_s':T,'cases':out},ensure_ascii=False,indent=2)+'\n')
 colors={'hold':'#566675','fast':'#cc7722','medium':'#1d78aa','slow':'#1c806c'};labels={'hold':'Hold output','fast':'Fast (0.5 × AET)','medium':'Medium (1 × AET)','slow':'Slow (2 × AET)'}
 fig,axs=plt.subplots(4,2,figsize=(13.3,12),sharex='col',constrained_layout=True)
 for col,(case,(alarm,vmin,runs,rows)) in enumerate(plotted.items()):
  for label in cases:
   run=runs[label];tt=np.array(run['time_s']);x=(tt-alarm)/60;end=rows[label]['actual_stop_s'];mask=np.ones(len(tt),bool)
   if end is not None:mask=tt<end
   x=x[mask]; power=np.array(run['power_MW'])[mask];loss=np.array(run['loss_m3_s'])[mask];water=np.array(run['water_m3'])[mask]-vmin;a=np.array([float('nan') if q is None else q/60 for q in run['AET_water_s']])[mask]
   for ax,y in zip(axs[:,col],(power,loss,water,a)):ax.plot(x,y,color=colors[label],label=labels[label],lw=1.7)
   if end is not None:
    for ax in axs[:,col]:ax.axvline((end-alarm)/60,color=colors[label],lw=.65,alpha=.3,ls=':')
  axs[0,col].set_title('IEEE 30-bus' if case=='IEEE30' else 'Shelby County',fontweight='bold');axs[2,col].axhline(0,color='#aa4444',lw=1,ls='--');axs[3,col].set_xlabel('Time after warning (min)')
  for ax in axs[:,col]:ax.grid(alpha=.2)
 for ax,label in zip(axs[:,0],('Affected unit output (MW)','Water loss (m³/s)','Water above boundary (m³)','Estimated water AET (min)')):ax.set_ylabel(label)
 axs[0,0].legend(fontsize=8,loc='upper right');fig.suptitle('Cold-end mechanism: prescribed output trajectories (not grid dispatch)',fontweight='bold')
 path=R/'结果/水量缓冲_降载机制对照.png';fig.savefig(path,dpi=180);plt.close(fig);print('Saved',dest,path)
if __name__=='__main__':main()
