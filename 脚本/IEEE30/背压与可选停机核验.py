#!/usr/bin/env python3
"""Selected-run capability replay and exploratory static shutdown enumeration.
No writes to original program, selected results, or manuscript.
Shutdown profile and rates are assumptions, not equipment calibration.
"""
from pathlib import Path
import importlib.util,sys,inspect,json,math
import numpy as np
R=Path(__file__).resolve().parents[2]
def load(p,n):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);sys.modules[n]=m;s.loader.exec_module(m);return m

def main():
 main=load(R/'脚本/IEEE30/IEEE30_主程序.py','stop_primary');shelby=load(R/'脚本/Shelby County/Shelby_County_主程序.py','stop_shelby');source=inspect.getsource(main.optimize_dc)
 # Fixed stop and start specified for each enumerated LP. 60-s linear transition
 # from assumed Pmin to zero; ramp limit applies only before transition start.
 t='times=knots(T,alarm,trip,step);K=len(times);ng,nb,nl=g.ng,g.nb,g.nl'
 assert t in source
 source=source.replace(t,'times=knots(T,alarm,trip,step);times=np.asarray(sorted(set(times.tolist())|{trip-60}),dtype=int);K=len(times);ng,nb,nl=g.ng,g.nb,g.nl')
 t='limits=sy.RU.copy();limits[F]=sy.PMAX[F]';assert t in source
 source=source.replace(t,'limits=sy.RU.copy();limits[F]=NORMAL_RATE*sy.PMAX[F]/60.')
 t='bu.append(float(limits[i]*dt+(d*sy.P0[i] if not k else 0.)))';assert t in source
 source=source.replace(t,'bu.append(float((sy.PMAX[F] if i==F and times[k]>trip-60 else limits[i]*dt)+(d*sy.P0[i] if not k else 0.)))')
 t='bounds += [(0.,float(v)) for v in ubpg.ravel()]';assert t in source
 source=source.replace(t,'''for k,t in enumerate(times):
        for i in range(ng):
            low=0.;high=float(ubpg[k,i])
            if i==F and t<trip-60: low=0.4*sy.PMAX[F]
            elif i==F and trip-60<=t<=trip:
                low=0.4*sy.PMAX[F]*(trip-t)/60.;high=min(high,low)
            bounds.append((float(low),float(high)))''')
 ns=main.__dict__.copy();exec(source,ns);candidate=ns['optimize_dc'];results={}
 for case in ['IEEE30','Shelby']:
  main.CASE_PATH=R/('data/IEEE30/case30.m' if case=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');main.GRID=main.load_case();ns['GRID']=main.GRID
  base=main.load_base_module()
  if case=='Shelby':base.case_data=lambda name='shelby59',generator_cost_ratio=.2:shelby.custom_case_data(base,name,generator_cost_ratio)
  rho=.45 if case=='IEEE30' else .2;sy,m,cold,engine,pmin=base.case_data('ieee30' if case=='IEEE30' else 'shelby59',generator_cost_ratio=rho)
  file=R/('结果/IEEE30_DCOPF/ieee30_selected_run.json' if case=='IEEE30' else '结果/Shelby_County_DCOPF/shelby_county_selected_run.json');saved=json.loads(file.read_text())['active'];records={}
  for policy in ['static','dynamic']:
   item=saved[policy];tr=item['trajectory'];desired=np.asarray(tr['p_all_mw'])[:,sy.F];stop=item['trip'] if item['trip'] is not None else 18001;r=base.replay(engine,m,sy,desired,stop,18000)
   n=len(r.p_mw);p=desired[:n];caps=np.asarray(r.p_cap_mw);diff=p-caps;online=np.arange(n)<stop;ix=np.flatnonzero(online);j=int(ix[np.argmax(diff[ix])]);records[policy]={'saved_original_requested_capability_violations':item['cap'],'replay_recorded_exceedances':int(r.notes['capability_violation_count']),'max_replayed_power_minus_cap_MW':float(diff[j]),'at_s':j,'requested_power_MW':float(p[j]),'physical_cap_MW':float(caps[j]),'replay_stop':r.mechanism,'max_abs_replay_power_difference_MW':float(np.max(np.abs(np.asarray(r.p_mw)-p)))}
  def run_enumeration(rate):
   ns['NORMAL_RATE']=rate
   trials=[]
   def enumerator(T,alarm,trip,water0,vmin,a,b,step,caps,sy):
    choices=sorted(set(range(alarm+60,trip+1,120))|{trip});best=None
    for end in choices:
     if end-alarm<60:continue
     try:
      sol=candidate(T,alarm,end,water0,vmin,a,b,step,caps,sy)
      trials.append({'local_stop_s':end,'local_start_s':end-60,'objective':sol['objective_cost'],'ens':sol['ens'],'status':'feasible'})
      if best is None or sol['objective_cost']<best['objective_cost']-1e-9:best=sol
     except (ValueError,RuntimeError) as e:trials.append({'local_stop_s':end,'status':'failed','reason':str(e)})
    if best is None:raise RuntimeError('no feasible enumerated stop')
    return best
   base.optimize=enumerator
   out=base.scenario('ieee30' if case=='IEEE30' else 'shelby59',T=18000,step=60,mode='static',generator_cost_ratio=rho,warning_alpha=.12,include_trajectory=True)
   if out['static'] is None:
    return {'candidate_count':len(trials),'feasible_count':0,'failures':out['failures'],'trials':trials}
   obj=out['static'];trip=obj['trip'];arr=np.asarray(obj['trajectory']['p_all_mw'])[:,sy.F];start=trip-60 if trip is not None else None
   check={}
   if start is not None:
    expected=pmin*(trip-np.arange(start,trip+1))/60
    check={'transition_start_s':start,'transition_stop_s':trip,'max_transition_profile_error_MW':float(np.max(np.abs(arr[start:trip+1]-expected))),'normal_online_below_pmin_samples':int(np.count_nonzero((arr[out['alarm']:start]>1e-7)&(arr[out['alarm']:start]<pmin-1e-7))),'normal_max_down_rate_MW_per_min':float(max(0.,-np.diff(arr[out['alarm']-1:start+1]).min(initial=0))*60),'transition_down_rate_MW_per_min':float(pmin),'max_capability_violations':obj['cap']}
   return {'candidate_spacing_s':120,'transition_s':60,'normal_ramp_pmax_per_min':rate,'pmin_fraction':.4,'candidate_count':len(trials),'feasible_count':sum(x['status']=='feasible' for x in trials),'trials':trials,'alarm_s':out['alarm'],'forecast_deadline_s':out['deadline'],'failures':out['failures'],'ens_MWh':obj['ens'],'peak_MW':obj['peak'],'min_water_m3':obj['min_water'],'reason':obj['reason'],'verification':check}
  results[case]={'capability_audit':records,'enumeration':{'rate_0.007':run_enumeration(.007),'rate_0.05':run_enumeration(.05)}}
  print(case,json.dumps(results[case],ensure_ascii=False),flush=True)
  (R/'结果/背压与可选停机核验.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__':main()
