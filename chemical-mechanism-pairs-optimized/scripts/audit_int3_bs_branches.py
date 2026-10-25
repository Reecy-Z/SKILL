#!/usr/bin/env python3
"""Independent free-SCC branch checks for Int3; never changes released data."""
import argparse,json,pathlib,time,shutil
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from tblite.interface import Result
from check_int3_bs import calculator,seed_file,spin_metrics,SOURCE
from mechanism_pairs import load,save

def check(task):
 geometry_path,geometry_field,name,guess,outbase,source_wave=task
 n=load(SOURCE);x=np.array(load(geometry_path)[geometry_field]);out=pathlib.Path(outbase)/name/guess;out.mkdir(parents=True,exist_ok=True);started=time.monotonic()
 row={'geometry':name,'guess':guess,'q':0,'uhf':0,'local_spin_constraints':False,'geometry_path':str(geometry_path),'geometry_field':geometry_field}
 try:
  c=calculator(n,x)
  if guess=='source_BS_restart':
   r=Result();r.load(str(source_wave));r=c.singlepoint(r)
  else:
   r=c.singlepoint()
   if guess!='zero':
    r=seed_file(c,r,out,'Ru_C32',.8 if guess=='Ru_C32_0p8' else 1.5);r=c.singlepoint(r)
  E1=float(r.get('energy'));m1=spin_metrics(c,r)
  r=c.singlepoint(r);r=c.singlepoint(r);m=spin_metrics(c,r)
  r.save(str(out/'converged.npz'))
  with np.load(out/'converged.npz') as z:kt=float(z['tblite0_kt'][0])
  row.update(status='ok',energy_Ha=float(r.get('energy')),metrics=m,repeat_energy_change_Ha=float(r.get('energy'))-E1,repeat_spin_maxdiff=float(np.max(np.abs(np.array(m1['spin'])-m['spin']))),electronic_kT_Ha=kt,electronic_temperature_K=kt/3.166808578545117e-6,C30_C32_A=float(np.linalg.norm(x[29]-x[31])),coordinates_angstrom=x.tolist(),symbols=n['symbols'])
 except Exception as e:row.update(status='failed',error=repr(e))
 row['elapsed_s']=time.monotonic()-started;save(out/'result.json',row)
 for fname in ['default.npz','seed.npz']:(out/fname).unlink(missing_ok=True)
 return row

def main():
 ap=argparse.ArgumentParser();ap.add_argument('--base',type=pathlib.Path,required=True);a=ap.parse_args();base=a.base;controls=base.parent/'148_Int3_spGFN2'
 geometries=[(SOURCE,'source_coordinates_angstrom','source')]
 for p in sorted((base/'optimize').glob('*/result.json')):
  if load(p)['optimization_converged']:geometries.append((p,'coordinates_angstrom','BS_opt_'+p.parent.name))
  elif p.parent.name=='Ru_C32_0p8_maxiter1':geometries.append((p,'coordinates_angstrom','warm_first_accepted'))
 for name in ['spGFN2_M1','spGFN2_M3']:
  p=controls/name/'result.json';assert load(p)['converged'];geometries.append((p,'coordinates_angstrom',name+'_opt'))
 source_wave=base/'screen'/'Ru_C32_0p8'/'converged.npz'
 tasks=[(*g,guess,str(base/'branch_audit'),str(source_wave)) for g in geometries for guess in ['zero','Ru_C32_0p8','Ru_C32_1p5','source_BS_restart']]
 rows=[];pending=[]
 for task in tasks:
  f=base/'branch_audit'/task[2]/task[3]/'result.json'
  if f.exists() and load(f).get('status')=='ok':rows.append(load(f))
  else:pending.append(task)
 with ProcessPoolExecutor(max_workers=min(24,len(tasks))) as pool:
  for row in pool.map(check,pending):
   rows.append(row);save(base/'branch_audit'/'report.json',rows);print(json.dumps({k:row.get(k) for k in ['geometry','guess','status','energy_Ha','error']}),flush=True)
if __name__=='__main__':main()
