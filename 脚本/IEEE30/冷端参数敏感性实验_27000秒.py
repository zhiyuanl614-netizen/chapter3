#!/usr/bin/env python3
"""Independent OAT cold-end sensitivity. No edits to baseline scripts or runs."""
from pathlib import Path
from dataclasses import replace
import importlib.util,sys,json,lzma,traceback
import numpy as np
R=Path(__file__).resolve().parents[2];T=27000;ALPHA=.12;STEP=60

def load(path,name):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m

def plain(x):
 if isinstance(x,np.ndarray):return x.tolist()
 if isinstance(x,np.generic):return x.item()
 raise TypeError(str(type(x)))

def write(path,obj,compressed=False):
 if compressed:
  with lzma.open(path,'wt',encoding='utf8',preset=6) as f:json.dump(obj,f,ensure_ascii=False,separators=(',',':'),default=plain,allow_nan=False)
 else:path.write_text(json.dumps(obj,ensure_ascii=False,indent=2,default=plain,allow_nan=False)+'\n')

def cross(t,v,vmin):
 a=np.flatnonzero(np.asarray(v)<=vmin+1e-10)
 if not len(a):return None
 i=int(a[0]);return float(t[i]) if i==0 or v[i]==v[i-1] else float(t[i-1]+(v[i-1]-vmin)/(v[i-1]-v[i])*(t[i]-t[i-1]))

def main():
 pri=load(R/'脚本/IEEE30/IEEE30_主程序.py','param_primary');sh=load(R/'脚本/Shelby County/Shelby_County_主程序.py','param_shelby');audit=load(R/'脚本/IEEE30/主动策略逐秒网络可行性核验.py','param_audit');audit.T=T
 settings=[('baseline',None,1.)]+[('area', 'basin_area_m2',x) for x in (.5,.8,1.2,1.5)]+[('CoC','cycles_of_concentration',x) for x in (2.,6.)]+[(key,field,x) for key,field in [('tau_p','pump_tau_s'),('tau_c','condenser_tau_s'),('tau_T','tower_tau_s')] for x in (.5,1.5)]+[('cleanliness','condenser_cleanliness',.85)]
 assert len(settings)==14
 outdir=R/'结果/冷端参数敏感性_27000秒';outdir.mkdir(parents=True,exist_ok=True);allres={'status':'in_progress','assumptions':'OAT; alpha .12, original rho, T=27000; physical dt 1s; LP max 60s; no delay; scenario-specific PA; initial balance shortfall counted consistently in PA/SP/DP; no post-shutdown simulation. Full files per scenario.', 'cases':{}}
 for case in ('IEEE30','Shelby'):
  pri.CASE_PATH=R/('data/IEEE30/case30.m' if case=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');pri.GRID=pri.load_case();base=pri.load_base_module();base.optimize=pri.optimize_dc;rho=.45 if case=='IEEE30' else .2
  if case=='Shelby':original=lambda case='shelby59',generator_cost_ratio=.2:sh.custom_case_data(base,case,generator_cost_ratio)
  else:original=base.case_data
  selected=json.loads((R/('结果/IEEE30_DCOPF/ieee30_selected_run.json' if case=='IEEE30' else '结果/Shelby_County_DCOPF/shelby_county_selected_run.json')).read_text());res=[];allres['cases'][case]=res
  for n,(factor,field,value) in enumerate(settings):
   label=f'{case}_{n:02d}_{factor}_{value:g}';e={'id':label,'factor':factor,'field':field,'setting':value,'setting_type':'absolute' if factor in ('CoC','cleanliness') else 'multiplier','status':'in_progress'};full={}
   try:
    def wrapper(case_arg='ieee30',generator_cost_ratio=rho,**kw):
     sy,m,cold,eng,pmin=original(case_arg,generator_cost_ratio=generator_cost_ratio)
     if field is not None:
      old=getattr(m,field);new=value if factor in ('CoC','cleanliness') else old*value;m=replace(m,**{field:new})
     return sy,m,cold,eng,pmin
    base.case_data=wrapper;sy,m,cold,eng,pmin=base.case_data('ieee30' if case=='IEEE30' else 'shelby59',generator_cost_ratio=rho);v0=cold.basin_v0_m3(m);vmin=cold.basin_vmin_m3(m);warn=vmin+ALPHA*(v0-vmin)
    e['actual_parameter_value']=None if field is None else getattr(m,field);e['v0_m3']=v0;e['vmin_m3']=vmin;e['warning_volume_m3']=warn
    initial=cold.steady_state(m,p_setpoint_mw=float(sy.P0[sy.F]));e['initial_p_mw']=float(initial['p_avail_mw']);e['initial_backpressure_kPa']=float(initial['backpressure_kpa']);e['initial_shortfall_mw']=max(0.,float(sy.P0[sy.F]-initial['p_avail_mw']))
    sched=np.broadcast_to(sy.P0,(T+1,sy.N)).copy();hold=base.replay(eng,m,sy,sched[:,sy.F],T+1,T);t=np.asarray(hold.t_s);vol=np.asarray(hold.volume_m3);loss=np.asarray(hold.loss_m3s);alarms=np.flatnonzero(vol<=warn+1e-8);alarm=int(t[alarms[0]]) if len(alarms) else None;bt=cross(t,vol,vmin);trip=int(round(hold.t_trip_h*3600)) if hold.t_trip_h is not None else None
    e['physical']={'alarm_s':alarm,'boundary_s_interpolated':bt,'trip_s':trip,'stop_reason':hold.mechanism,'capability_violations':int(hold.notes['capability_violation_count']),'warning_water_m3':float(vol[alarms[0]]) if alarm is not None else None,'warning_loss_m3_s':float(loss[alarms[0]]) if alarm is not None else None,'warning_AET_s':float((vol[alarms[0]]-vmin)/loss[alarms[0]]) if alarm is not None and loss[alarms[0]]>0 else None,'boundary_to_trip_s':trip-bt if trip is not None and bt is not None else None}
    full['passive_physical']={key:getattr(hold,key) for key in ('t_s','volume_m3','loss_m3s','p_mw','p_cap_mw','pb_kpa','qcw_frac','tin_c','tsat_c')}
    # pre-trip cap clipping makes original PA dispatch infeasible: flag and do not claim it.
    if e['initial_shortfall_mw']>1e-6 or hold.notes['capability_violation_count']:
     e['passive']={'status':'unverified_capability_violation','count':int(hold.notes['capability_violation_count'])}
    elif trip is not None and 0<trip<T:
     pa=pri.passive_dc(base,T,STEP,rho);tr=pa.pop('trajectory');gap=float(sy.L-sy.P0.sum())
     if gap < -1e-7:raise ValueError('Initial generation exceeds demand; no shedding-based balance possible')
     gap=max(0.,gap);svec=np.asarray(tr['load_shed_mw']).copy();svec[:trip]=gap
     ch=audit.evaluate(pri.GRID,tr['p_all_mw'],svec,[trip-1,trip,trip+1],sy.RU)
     adj=gap*trip/3600.;orig=pa['ens_mwh'];pa['ens_mwh']=orig+adj;pa['peak_unserved_mw']=max(pa['peak_unserved_mw'],gap)
     tr['load_shed_mw']=svec;full['passive_network_trajectory']=tr
     e['passive']={'status':'solved' if not ch['breakpoint_solver_failures'] else 'witness_failed_not_verified',**pa,'original_PA_convention_ens_mwh':orig,'pretrip_rounding_gap_mw':gap,'pretrip_rounding_adjustment_mwh':adj,'witness':ch}
    elif trip is None:
     gap=float(sy.L-sy.P0.sum())
     if gap < -1e-7:raise ValueError('Initial generation exceeds demand; no shedding-based balance possible')
     gap=max(0.,gap);shed=np.full(T,gap);ch=audit.evaluate(pri.GRID,sched,shed,[0,T-1],sy.RU)
     if ch['breakpoint_solver_failures']:
      e['passive']={'status':'no_trip_witness_failed_not_evaluated','witness':ch}
     else:e['passive']={'status':'no_trip_witness_verified','ens_mwh':gap*T/3600.,'peak_unserved_mw':gap,'trip_s':None,'pretrip_rounding_gap_mw':gap,'original_PA_convention_ens_mwh':0.,'pretrip_rounding_adjustment_mwh':gap*T/3600.,'witness':ch}
    else:e['passive']={'status':'trip_outside_valid_horizon','trip_s':trip}
    if alarm is None or alarm<=0 or alarm>=T or (trip is not None and trip<=alarm) or e['initial_shortfall_mw']>1e-6 or any(abs(float(x)-sy.P0[sy.F])>1e-6 for x in hold.p_mw[:(alarm+1 if alarm is not None else 0)]):
     e['active']={'status':'no_valid_warning_or_initial_state','static':None,'dynamic':None}
    else:
     pri.DC_CHECKS.clear();act=base.scenario('ieee30' if case=='IEEE30' else 'shelby59',T=T,step=STEP,replan=60,mode='both',generator_cost_ratio=rho,warning_alpha=ALPHA,include_trajectory=True)
     a={'status':'solved' if act.get('static') is not None and act.get('dynamic') is not None else 'failed','failures':act['failures'],'updates':act['updates'],'alarm_s':act['alarm'],'aet_s':act['aet'],'static':None,'dynamic':None};full['lp_checks']=pri.DC_CHECKS.copy()
     for mode in ('static','dynamic'):
      z=act.get(mode)
      if z is None:continue
      tr=z.pop('trajectory');full[mode+'_trajectory']=tr
      events=[alarm]+([z['trip']-1,z['trip'],z['trip']+1] if z['trip'] is not None else [])+([u[0] for u in act['updates']] if mode=='dynamic' else [])
      chk=audit.evaluate(pri.GRID,tr['p_all_mw'],tr['load_shed_mw'],events,sy.RU)
      P=np.asarray(tr['p_all_mw']);diff=np.diff(P[:T],axis=0);h=np.arange(sy.N)!=sy.F
      chk['healthy_up_excess_MW_s']=float(max(0.,np.max(diff[:,h]-sy.RU[h])));chk['healthy_down_MW_s']=float(max(0.,-np.min(diff[:,h])));chk['affected_up_MW_s']=float(max(0.,np.max(diff[:,sy.F])));chk['affected_down_excess_MW_s']=float(max(0.,-np.min(diff[:,sy.F])-sy.PMAX[sy.F]))
      z['network_witness']=chk;z['boundary_s_interpolated']=cross(tr['time_s'],tr['water_m3'],vmin);z['interpretation_valid']=not bool(chk['breakpoint_solver_failures']) and z['cap']==0 and chk['healthy_up_excess_MW_s']<1e-5 and chk['healthy_down_MW_s']<1e-5
      a[mode]=z
     e['active']=a
    if factor=='baseline':
     assert alarm==selected['active']['alarm'];assert trip==selected['passive_dc']['trip_s']
     e['baseline_validation']='Warning and passive protection times match 18000-second selected run. ENS and active schedules are reoptimized for 27000 seconds and must not be compared as identical.'
    e['status']='completed';write(outdir/(label+'.json.xz'),full,True)
   except Exception as exc:
    e['status']='error';e['error']=str(exc);e['traceback']=traceback.format_exc()
    if factor=='baseline':res.append(e);write(outdir/'汇总.json',allres);raise
   res.append(e);write(outdir/'汇总.json',allres)
   print(label,e['status'],'physical',e.get('physical',{}).get('alarm_s'),e.get('physical',{}).get('trip_s'),'PA',e.get('passive',{}).get('status'),'SP/DP',[(e.get('active',{}).get(k) or {}).get('ens') for k in ('static','dynamic')], e.get('error',''),flush=True)
 allres['status']='complete';write(outdir/'汇总.json',allres);print('DONE',flush=True)
if __name__=='__main__':main()
