#!/usr/bin/env python3
"""Reconstruct DC witnesses at all piecewise-linear breakpoints in saved replay.
Convexity of fixed DC constraints makes linearly interpolated witnesses feasible
at each intervening one-second sample, to the measured numerical tolerances.
No selected-run or main solver files modified.
"""
from pathlib import Path
import json, importlib.util, sys
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import lil_matrix
R=Path(__file__).resolve().parents[2];T=18000

def load(p,n):
 spec=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(spec);sys.modules[n]=m;spec.loader.exec_module(m);return m

def setup(g):
 nb,nl=g.nb,g.nl;nv=2*nb+nl;A=lil_matrix((nb+nl+1,nv));
 for n in range(nb):
  A[n,n]=1
  for l in np.flatnonzero(g.inc[n]):A[n,2*nb+l]=-g.inc[n,l]
 for l in range(nl):
  A[nb+l,2*nb+l]=1
  if g.status[l]:A[nb+l,nb+g.fb[l]]=-g.bval[l];A[nb+l,nb+g.tb[l]]=g.bval[l]
 A[nb+nl,:nb]=1
 bounds=[(0.,float(g.pd[n])) for n in range(nb)]+[(0.,0.) if n==g.ref else (-np.pi,np.pi) for n in range(nb)]+[((-float(g.rate[l]),float(g.rate[l])) if g.status[l] else (0.,0.)) for l in range(nl)]
 return A.tocsr(),bounds

def evaluate(g,power,shed,eventpoints,rate):
 p=np.asarray(power[:T],float);s=np.asarray(shed[:T],float);assert p.shape==(T,g.ng) and s.shape==(T,)
 z=np.column_stack((p,s));slope=np.diff(z,axis=0);change=np.flatnonzero(np.max(np.abs(np.diff(slope,axis=0)),axis=1)>1e-9)+1
 knots=sorted(set([0,T-1]+change.tolist()+[max(0,min(T-1,t)) for t in eventpoints]));A,bounds=setup(g);nb,nl=g.nb,g.nl
 options={'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8};worst_eq=worst_lim=worst_shed=worst_interp=0.;fail=[];witness=[]
 for t in knots:
  inj=np.bincount(g.gb,weights=p[t],minlength=nb);rhs=np.zeros(nb+nl+1);rhs[:nb]=g.pd-inj;rhs[nb:nb+nl]=np.where(g.status,-g.bval*g.shift,0.);rhs[-1]=s[t]
  res=linprog(np.zeros(A.shape[1]),A_eq=A,b_eq=rhs,bounds=bounds,method='highs',options=options)
  if not res.success:fail.append({'t':t,'status':res.status,'message':res.message});continue
  x=res.x;worst_eq=max(worst_eq,float(np.max(np.abs(A@x-rhs))));worst_lim=max(worst_lim,float(np.max(np.maximum(np.abs(x[2*nb:][g.status])-g.rate[g.status],0),initial=0)));worst_shed=max(worst_shed,float(max(0.,-np.min(x[:nb]),np.max(x[:nb]-g.pd))))
  witness.append((t,x))
 for a,b in zip(knots[:-1],knots[1:]):
  f=np.arange(b-a+1,dtype=float)/(b-a);v=z[a]+f[:,None]*(z[b]-z[a]);worst_interp=max(worst_interp,float(np.max(np.abs(v-z[a:b+1]))))
 # Check interpolated witness against all constraints explicitly in chunks.
 worst_all_eq=worst_all_bound=0.;max_angle=0.
 if not fail:
  for (a,x),(b,y) in zip(witness[:-1],witness[1:]):
   frac=np.arange(b-a+1,dtype=float)/(b-a);X=x[None,:]+frac[:,None]*(y-x)[None,:]
   inj=np.zeros((b-a+1,nb))
   for i in range(g.ng):inj[:,g.gb[i]]+=p[a:b+1,i]
   rhs=np.empty((b-a+1,nb+nl+1));rhs[:,:nb]=g.pd-inj;rhs[:,nb:nb+nl]=np.where(g.status,-g.bval*g.shift,0.);rhs[:,-1]=s[a:b+1]
   worst_all_eq=max(worst_all_eq,float(np.max(np.abs((A@X.T).T-rhs))))
   low=np.array([v[0] for v in bounds]);high=np.array([v[1] for v in bounds]);worst_all_bound=max(worst_all_bound,float(max(0.,np.max(low-X),np.max(X-high))));max_angle=max(max_angle,float(np.max(np.abs(X[:,nb:2*nb]))))
 return {'samples_checked':T,'breakpoints':len(knots),'breakpoint_solver_failures':fail,'max_input_interpolation_error_MW':worst_interp,'max_endpoint_equality_residual':worst_eq,'max_endpoint_line_violation_MW':worst_lim,'max_endpoint_shed_bound_violation_MW':worst_shed,'max_all_seconds_dc_equality_residual':worst_all_eq if not fail else None,'max_all_seconds_variable_bound_violation':worst_all_bound if not fail else None,'max_angle_rad':max_angle if not fail else None}

def main():
 pri=load(R/'脚本/IEEE30/IEEE30_主程序.py','net_audit_primary');sh=load(R/'脚本/Shelby County/Shelby_County_主程序.py','net_audit_shelby');out={}
 for case in ('IEEE30','Shelby'):
  pri.CASE_PATH=R/('data/IEEE30/case30.m' if case=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');g=pri.load_case();base=pri.load_base_module()
  if case=='Shelby':base.case_data=lambda case='shelby59',generator_cost_ratio=.2:sh.custom_case_data(base,case,generator_cost_ratio)
  rho=.45 if case=='IEEE30' else .2;sy,_,_,_,_=base.case_data('ieee30' if case=='IEEE30' else 'shelby59',generator_cost_ratio=rho)
  pth=R/('结果/IEEE30_DCOPF/ieee30_selected_run.json' if case=='IEEE30' else '结果/Shelby_County_DCOPF/shelby_county_selected_run.json');act=json.loads(pth.read_text())['active'];res={}
  for mode in ('static','dynamic'):
   o=act[mode];tr=o['trajectory'];P=np.array(tr['p_all_mw']);shed=np.array(tr['load_shed_mw']);events=[act['alarm']];
   if o['trip'] is not None:events += [o['trip']-1,o['trip'],o['trip']+1]
   if mode=='dynamic':events += [t+dt for t,kind,*_ in act['updates'] for dt in (-1,0,1)]
   chk=evaluate(g,P,shed,events,sy.RU);H=np.arange(g.ng)!=sy.F;dp=np.diff(P[:T],axis=0);chk['max_healthy_ramp_excess_MW_per_s']=float(max(0.,np.max(dp[:,H]-sy.RU[H])));chk['max_healthy_down_MW_per_s']=float(max(0.,-np.min(dp[:,H])));chk['max_affected_increase_MW_per_s']=float(max(0.,np.max(dp[:,sy.F])));chk['max_affected_down_MW_per_s']=float(max(0.,-np.min(dp[:,sy.F])));chk['affected_nominal_ramp_excess_MW_per_s']=float(max(0.,-np.min(dp[:,sy.F])-sy.PMAX[sy.F]));chk['max_rated_output_excess_MW']=float(max(0.,np.max(P[:T]-sy.PMAX)));chk['update_count']=len(act['updates']) if mode=='dynamic' else 0;chk['stop_s']=o['trip'];chk['replay_capability_truncation_count']=o['cap']
   res[mode]=chk;print(case,mode,json.dumps(chk,ensure_ascii=False),flush=True)
  out[case]=res
  (R/'结果/主动策略逐秒网络可行性核验.json').write_text(json.dumps({'approach':'Independent DC feasible witness on trajectory linear breakpoints, witness interpolation checked at every sample 0..17999; no original files changed.','results':out},indent=2,ensure_ascii=False)+'\n')
if __name__=='__main__':main()
