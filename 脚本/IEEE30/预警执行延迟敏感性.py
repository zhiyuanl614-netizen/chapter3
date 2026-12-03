#!/usr/bin/env python3
"""Standalone delayed-start sensitivity; reads but never edits main scripts/results."""
from pathlib import Path
from types import SimpleNamespace
import importlib.util,sys,json,gzip
import numpy as np
R=Path(__file__).resolve().parents[2];T=18000;STEP=60

def load(path,name):
 s=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m

def main():
 pri=load(R/'脚本/IEEE30/IEEE30_主程序.py','delay_primary');sh=load(R/'脚本/Shelby County/Shelby_County_主程序.py','delay_shelby');audit=load(R/'脚本/IEEE30/主动策略逐秒网络可行性核验.py','delay_audit');out={}
 for case in ('IEEE30','Shelby'):
  pri.CASE_PATH=R/('data/IEEE30/case30.m' if case=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');pri.GRID=pri.load_case();base=pri.load_base_module();base.optimize=pri.optimize_dc
  if case=='Shelby':base.case_data=lambda case='shelby59',generator_cost_ratio=.2:sh.custom_case_data(base,case,generator_cost_ratio)
  sy,m,cold,engine,pmin=base.case_data('ieee30' if case=='IEEE30' else 'shelby59',generator_cost_ratio=.45 if case=='IEEE30' else .2)
  source=R/('结果/IEEE30_DCOPF/ieee30_selected_run.json' if case=='IEEE30' else '结果/Shelby_County_DCOPF/shelby_county_selected_run.json');j=json.loads(source.read_text());act=j['active'];alarm=act['alarm'];aet=act['aet'];vmin=cold.basin_vmin_m3(m);F=sy.F
  schedule=np.broadcast_to(sy.P0,(T+1,sy.N)).copy();hold=base.replay(engine,m,sy,schedule[:,F],T+1,T);boundary=next((int(t) for t,v in zip(hold.t_s,hold.volume_m3) if v<=vmin+1e-10),None);trip=int(round(hold.t_trip_h*3600))
  results=[]
  for fraction in (0,.25,.5,.75,.9,1.,1.1):
   delay=int(round(fraction*aet));start=alarm+delay;entry={'fraction_initial_AET':fraction,'delay_s':delay,'start_s':start,'hold_first_boundary_sample_s':boundary,'hold_trip_s':trip}
   if start>=boundary or start>=trip:
    entry.update(status='no_water_backed_start',explanation='Boundary or protection reached before or at start; original PA network result shown, not an active dispatch.',water_above_boundary_at_start_m3=None,AET_at_start_s=None,static=None,dynamic=None)
    if start<=trip and start<len(hold.volume_m3):entry['water_above_boundary_at_start_m3']=float(hold.volume_m3[start]-vmin)
    results.append(entry);print(case,fraction,entry['status'],flush=True);continue
   water=float(hold.volume_m3[start]);q=float(hold.loss_m3s[start]);entry.update(water_above_boundary_at_start_m3=water-vmin,AET_at_start_s=(water-vmin)/q if q>0 else None)
   pri.DC_CHECKS.clear();plan,reason=base.lp(sy,T,start,water,vmin,q,STEP,m,cold)
   if plan is None:
    entry.update(status='initial_optimization_failed',explanation=reason,static=None,dynamic=None);results.append(entry);print(case,fraction,entry['status'],reason,flush=True);continue
   trajectory,stop=base.apply(schedule,plan,start,T);interval=max(1,min(60,max(1,plan['deadline']-start)//2));entry['initial_deadline_s']=plan['deadline'];entry['update_interval_s']=interval
   sp=base.outcome(sy,m,engine,T,trajectory,stop,pmin,include_trajectory=True)
   traj=trajectory.copy();current_stop=stop;updates=[]
   for t in range(start+interval,T,interval):
    if current_stop<=t or traj[t-1,F]<=1e-7:break
    prefix=np.r_[traj[:t,F],traj[t-1,F]];obs=base.replay(engine,m,sy,prefix,current_stop,t)
    if obs.t_trip_h is not None or obs.notes['capability_violation_count']>0:break
    p0=traj[t-1].copy();p0[F]=obs.p_mw[-1]
    if p0[F]<=1e-7:break
    now=SimpleNamespace(N=sy.N,F=F,P0=p0,PMAX=sy.PMAX,RU=sy.RU,L=sy.L,cgen=sy.cgen,c_shed=sy.c_shed)
    nxt,why=base.lp(now,T,t,float(obs.volume_m3[-1]),vmin,obs.loss_m3s[-1],STEP,m,cold)
    if nxt is None:updates.append([t,'failed',why]);continue
    traj,current_stop=base.apply(traj,nxt,t,T);updates.append([t,'replanned',nxt['deadline']])
   dp=base.outcome(sy,m,engine,T,traj,current_stop,pmin,include_trajectory=True)
   for name,obj in [('static',sp),('dynamic',dp)]:
    tr=obj['trajectory'];events=[start]+([obj['trip']-1,obj['trip'],obj['trip']+1] if obj['trip'] is not None else [])+([u[0] for u in updates] if name=='dynamic' else [])
    check=audit.evaluate(pri.GRID,tr['p_all_mw'],tr['load_shed_mw'],events,sy.RU);obj['independent_dc_witness']=check
    obj['trajectory']={k:(v.tolist() if isinstance(v,np.ndarray) else v) for k,v in tr.items()}
   entry.update(status='solved',static=sp,dynamic=dp,updates=updates,lp_solve_checks=pri.DC_CHECKS.copy());results.append(entry)
   print(case,fraction,'SP',sp['ens'],'DP',dp['ens'],'trip',sp['reason'],dp['reason'],'witness failures',len(sp['independent_dc_witness']['breakpoint_solver_failures']),len(dp['independent_dc_witness']['breakpoint_solver_failures']),flush=True)
  for name,key in [('static','static'),('dynamic','dynamic')]:
   x=results[0][name];ref=act[key];assert abs(x['ens']-ref['ens'])<1e-6,(case,name,x['ens'],ref['ens']);assert x['trip']==ref['trip'],(case,name,x['trip'],ref['trip'])
  out[case]={'alarm_s':alarm,'initial_AET_s':aet,'vmin_m3':vmin,'passive':j['passive_dc'],'zero_delay_validation':'ENS within 1e-6 MWh and event time equal to selected run for both policies','results':results}
  dest=R/'结果/预警执行延迟敏感性_完整轨迹.json.gz';payload={'assumptions':'One initial warning-to-start delay; hold full initial generation until start; use actual physical state and re-optimize; subsequent DP replans assumed instantaneous; no alpha change; no post-boundary initiation; 1 s physical replay, 60 s LP knots and capped DP interval. Failures are not excluded.','cases':out};
  with gzip.open(dest,'wt',encoding='utf-8') as f: json.dump(payload,f,ensure_ascii=False,separators=(',',':'),default=lambda x:x.tolist() if isinstance(x,np.ndarray) else x.item() if hasattr(x,'item') else str(x))
  import copy
  summary=copy.deepcopy(payload)
  for case_data in summary['cases'].values():
   case_data['passive'].pop('trajectory',None)
   for item in case_data['results']:
    item.pop('lp_solve_checks',None)
    for mode in ('static','dynamic'):
     if item[mode] is not None:item[mode].pop('trajectory',None)
  (R/'结果/预警执行延迟敏感性.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
 print('Saved',dest,flush=True)
if __name__=='__main__':main()
