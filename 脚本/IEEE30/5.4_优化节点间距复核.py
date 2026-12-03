#!/usr/bin/env python3
"""Reproduce the IEEE30 SPD knot-spacing comparison without overwriting main runs."""
from pathlib import Path
import importlib.util,json,sys,time
R=Path(__file__).resolve().parents[2]
spec=importlib.util.spec_from_file_location('dc_grid_audit',R/'脚本/IEEE30/IEEE30_主程序.py');p=importlib.util.module_from_spec(spec);sys.modules[spec.name]=p;spec.loader.exec_module(p)
b=p.load_base_module();b.optimize=p.optimize_dc
out=R/'结果/IEEE30_DCOPF/优化节点间距复核.json';records={}
for dt in (60,120,30,15,5):
 start=time.time();print('starting step',dt,flush=True)
 try:
  p.DC_CHECKS.clear();pr=p.passive_dc(b,18000,dt,.45);r=b.scenario('ieee30',T=18000,step=dt,replan=60,mode='static',generator_cost_ratio=.45,warning_alpha=.12,include_trajectory=False)
  rec={'status':'success','step_s':dt,'physical_step_s':1,'T_s':18000,'alpha':.12,'rho':.45,'passive_ens_mwh':pr['ens_mwh'],'spd_ens_mwh':r['static']['ens'],'spd_peak_mw':r['static']['peak'],'alarm_s':r['alarm'],'planned_shutdown_s':r['static']['trip'],'elapsed_s':time.time()-start}
 except Exception as exc:rec={'status':'failed','step_s':dt,'error':str(exc),'elapsed_s':time.time()-start}
 records[str(dt)]=rec;out.write_text(json.dumps({'method':'re-run of saved primary code without overwriting primary results; SPD and passive only','results':records},indent=2)+'\n');print(json.dumps(rec),flush=True)
