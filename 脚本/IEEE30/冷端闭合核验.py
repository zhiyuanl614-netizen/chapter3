#!/usr/bin/env python3
"""Recheck condenser closure and replay energy residuals without changing models or selected results."""
from pathlib import Path
import importlib.util,sys,json,math
import numpy as np
R=Path(__file__).resolve().parents[2]
def load(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
primary=load(R/'脚本/IEEE30/IEEE30_主程序.py','closure_primary');shelby=load(R/'脚本/Shelby County/Shelby_County_主程序.py','closure_shelby')
results={}
for name,file in [('IEEE30','结果/IEEE30_DCOPF/ieee30_selected_run.json'),('Shelby','结果/Shelby_County_DCOPF/shelby_county_selected_run.json')]:
 data=json.loads((R/file).read_text());primary.CASE_PATH=R/('data/IEEE30/case30.m' if name=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');primary.GRID=primary.load_case();base=primary.load_base_module()
 if name=='Shelby':base.case_data=lambda case='shelby59',generator_cost_ratio=.45:shelby.custom_case_data(base,case,generator_cost_ratio)
 sy,m,cold,engine,pmin=base.case_data('ieee30' if name=='IEEE30' else 'shelby59',generator_cost_ratio=.45 if name=='IEEE30' else .2)
 qd=cold.heat_reject_mw_th(m);rd=cold.design_delta_t_c(m);ntu=cold.tower_design_ntu(m);ua=cold.condenser_ua_design_mw_per_k(m);W,G=cold.condenser_exchange(m,m.qcw_design_m3s,clean_design=True);Cc=m.condenser_tau_s*G
 out={'reference':{'P_rated_MW':m.p_rated_mw,'q_design_m3s':m.qcw_design_m3s,'Qcond_design_MWth':qd,'design_range_K':rd,'design_NTU':ntu,'UA_design_MW_per_K':ua,'W_design_MW_per_K':W,'G_design_MW_per_K':G,'Cc_MJ_per_K':Cc}}
 for policy in ('passive','static','dynamic'):
  a=data['active'][policy];traj=a['trajectory'];power=np.asarray(traj['p_all_mw'])[:,sy.F]
  if policy=='passive':power=np.full(18001,sy.P0[sy.F]);stop=18001
  else:stop=18001 if a['trip'] is None else a['trip']
  run=base.replay(engine,m,sy,power,stop,18000)
  real_trip=None if run.t_trip_h is None else round(run.t_trip_h*3600)
  out[policy]={'event_s':real_trip,'mechanism':run.mechanism,'max_step_cond_energy_residual_MJ':run.max_energy_residual_mj,'min_volume_m3':min(run.volume_m3),'capability_violation_steps':run.notes['capability_violation_count'],'max_power_shortfall_MW':run.notes['max_power_shortfall_mw']}
 # At zero flow the implementation sets G=0. Analytic condenser test uses positive storage.
 zW,zG=cold.condenser_exchange(m,0.);new,removed,resid=cold.advance_condenser(40.,25.,100.,zG,Cc,1.)
 out['zero_flow_test']={'W':zW,'G':zG,'Tsat_old_C':40.,'Tsat_new_C':new,'heat_input_MW':100.,'removed_MW':removed,'residual_MJ':resid,'expected_Tsat_C':40.+100./Cc}
 results[name]=out
 print(name,json.dumps(out,ensure_ascii=False),flush=True)
(R/'结果/冷端闭合核验.json').write_text(json.dumps(results,indent=2,ensure_ascii=False)+'\n')
