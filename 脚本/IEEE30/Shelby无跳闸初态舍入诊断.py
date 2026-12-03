#!/usr/bin/env python3
"""Diagnose no-trip Shelby initial balance; leave formal PA unmodified."""
from pathlib import Path
import importlib.util,sys,json
import numpy as np
R=Path(__file__).resolve().parents[2];T=18000
def load(p,n):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);sys.modules[n]=m;s.loader.exec_module(m);return m
p=load(R/'脚本/IEEE30/IEEE30_主程序.py','shelby_rounding_primary');p.CASE_PATH=R/'data/Shelby/derived/case_shelby_county_dc.m';p.GRID=p.load_case();b=p.load_base_module();sh=load(R/'脚本/Shelby County/Shelby_County_主程序.py','shelby_rounding_case');audit=load(R/'脚本/IEEE30/主动策略逐秒网络可行性核验.py','shelby_rounding_audit')
sy,*_=sh.custom_case_data(b,'shelby59',.2);gap=float(sy.L-sy.P0.sum());assert 0<gap<1e-5
P=np.broadcast_to(sy.P0,(T+1,sy.N));zero=audit.evaluate(p.GRID,P,np.zeros(T),[0,T-1],sy.RU);balanced=audit.evaluate(p.GRID,P,np.full(T,gap),[0,T-1],sy.RU)
out={'qualification':'Diagnostic only: nonzero constant shedding differs from the original PA pre-trip convention; do not substitute into formal PA results.','gap_MW':gap,'energy_MWh_if_counted_all_window':gap*T/3600,'zero_shedding_witness':zero,'rounding_balanced_witness':balanced}
(R/'结果/冷端参数敏感性/Shelby初态舍入_诊断.json').write_text(json.dumps(out,indent=2)+'\n')
print('gap MW',gap,'diagnostic MWh',gap*T/3600,'witness failures',len(zero['breakpoint_solver_failures']),len(balanced['breakpoint_solver_failures']))
