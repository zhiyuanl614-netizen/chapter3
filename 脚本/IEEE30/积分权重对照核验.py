import sys,importlib.util,inspect,json,time
from pathlib import Path
import numpy as np
R=Path(__file__).resolve().parents[2]
def load(path,name):
 spec=importlib.util.spec_from_file_location(name,path);m=importlib.util.module_from_spec(spec);sys.modules[name]=m;spec.loader.exec_module(m);return m
primary=load(R/'脚本/IEEE30/IEEE30_主程序.py','review_primary');shelby=load(R/'脚本/Shelby County/Shelby_County_主程序.py','review_shelby')
src=inspect.getsource(primary.optimize_dc)
assert 'wl=(dt+1)/2.;wr=(dt-1)/2.' in src
src=src.replace('wl=(dt+1)/2.;wr=(dt-1)/2.','wl=dt/2.;wr=dt/2.')
src=src.replace('objective_check=abs(float(res.fun)-expected_cost)', 'objective_check=abs(float(res.fun) - float(np.dot(weights, shed.sum(axis=1) * sy.c_shed + pg @ sy.cgen))/3600.0)')
src=src.replace('water_used=(trip-alarm)*a+b*float(p[alarm:trip,F].sum())','water_used=(trip-alarm)*a+b*float(np.dot(water_weights,pg[:,F]))')
ns=primary.__dict__.copy();exec(src,ns);trap=ns['optimize_dc'];results={}
for name in ('IEEE30','Shelby'):
 primary.CASE_PATH=R/('data/IEEE30/case30.m' if name=='IEEE30' else 'data/Shelby/derived/case_shelby_county_dc.m');primary.GRID=primary.load_case();ns['GRID']=primary.GRID
 base=primary.load_base_module()
 if name=='Shelby':base.case_data=lambda case='shelby59',generator_cost_ratio=.45:shelby.custom_case_data(base,case,generator_cost_ratio)
 rho=.45 if name=='IEEE30' else .2
 for method,fn in [('left',primary.optimize_dc),('trap',trap)]:
  base.optimize=fn; t=time.time();r=base.scenario('ieee30' if name=='IEEE30' else 'shelby59',T=18000,step=60,replan=60,mode='both',generator_cost_ratio=rho,warning_alpha=.12,include_trajectory=False)
  data={k:r[k] for k in ['alarm','aet','deadline','failures']};data['static']=r['static'];data['dynamic']=r['dynamic'];data['updates']=len(r['updates']);data['time_s']=round(time.time()-t,2);results[name+'_'+method]=data;print(name,method,json.dumps(data,ensure_ascii=False,default=str),flush=True)
  (R/'结果/积分权重核验.json').write_text(json.dumps(results,ensure_ascii=False,indent=2,default=str))
