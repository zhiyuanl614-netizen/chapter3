#!/usr/bin/env python3
"""Validate saved PA/SP/DP accounting, same initial states and ramp assumptions.
Does not rerun optimizations, nor prove full nodal feasibility of active replay.
"""
from pathlib import Path
import json,importlib.util,sys
import numpy as np
R=Path(__file__).resolve().parents[2]
def load(p,name):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);sys.modules[name]=m;s.loader.exec_module(m);return m

def main():
 pri=load(R/'脚本/IEEE30/IEEE30_主程序.py','fair_primary');sh=load(R/'脚本/Shelby County/Shelby_County_主程序.py','fair_shelby');out={}
 for case in ['IEEE30','Shelby']:
  pri.CASE_PATH=R/('data/IEEE30/case30.m' if case=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');pri.GRID=pri.load_case();base=pri.load_base_module()
  if case=='Shelby':base.case_data=lambda case='shelby59',generator_cost_ratio=.2:sh.custom_case_data(base,case,generator_cost_ratio)
  rho=.45 if case=='IEEE30' else .2;sy,m,cold,engine,pmin=base.case_data('ieee30' if case=='IEEE30' else 'shelby59',generator_cost_ratio=rho)
  path=R/('结果/IEEE30_DCOPF/ieee30_selected_run.json' if case=='IEEE30' else '结果/Shelby_County_DCOPF/shelby_county_selected_run.json');j=json.loads(path.read_text());act=j['active'];T=18000;alarm=act['alarm'];res={}
  for name in ['passive','static','dynamic']:
   item=act[name];tr=item['trajectory'];p=np.array(tr['p_all_mw']);q=np.array(tr['load_shed_mw']);assert p.shape==(T+1,sy.N) and len(q)>=T
   gap=sy.L-p[:T].sum(axis=1);dp=np.diff(p,axis=0);healthy=np.arange(sy.N)!=sy.F
   ens=float(np.maximum(gap,0).sum()/3600);given=float(j['passive_dc']['ens_mwh'] if name=='passive' else item['ens'])
   k={'initial_p_max_difference_MW':float(np.max(np.abs(p[0]-sy.P0))),'pre_warning_max_initial_difference_MW':float(np.max(np.abs(p[:alarm]-sy.P0))),'demand_MW':float(tr['demand_mw']),'ens_from_power_MWh':ens,'ens_reported_MWh':given,'ens_abs_difference_MWh':abs(ens-given),'ens_from_shed_series_MWh':float(q[:T].sum()/3600),'max_power_balance_shed_gap_MW':float(np.max(np.abs(q[:T]-gap))),'max_healthy_up_ramp_excess_MW_per_s':float(max(0.,np.max(dp[:,healthy]-sy.RU[healthy]))),'max_healthy_down_MW_per_s':float(max(0.,-np.min(dp[:,healthy]))),'affected_rated_limit_excess_MW':float(max(0.,np.max(p[:,sy.F]-sy.PMAX[sy.F]))),'trip_s':item['trip'],'reason':item['reason']}
   if name=='passive':
    trip=item['trip'];k['healthy_movement_before_or_at_trip_MW']=float(np.max(np.abs(p[:trip+1,healthy]-sy.P0[healthy])));k['passive_network_residuals']={v:j['passive_dc'][v] for v in ('max_nodal_residual_mw','max_dc_equation_residual_mw','max_line_limit_violation_mw')}
   else:k.update(capability_violation_count=item['cap'],low_pmin_samples=item['low_pmin'],saved_total_weighted_cost=item['objective_cost'],generation_cost_plus_ens=float(item['generation_cost']+item['load_shed_cost']))
   res[name]=k
  out[case]={'T_s':T,'alarm_s':alarm,'rho':rho,'affected_generator_index':int(sy.F),'healthy_rate_pmax_per_min':.007,'results':res}
 (R/'结果/三策略比较口径核验.json').write_text(json.dumps(out,indent=2,ensure_ascii=False)+'\n');print(json.dumps(out,ensure_ascii=False,indent=2))
if __name__=='__main__':main()
