#!/usr/bin/env python3
"""Seed and track Sz0 broken-symmetry spGFN2 for source Int3; diagnostic only."""
import argparse,pathlib,time,json,io,zipfile,copy
import numpy as np
from scipy.optimize import minimize
from tblite.interface import Calculator,Result
from mechanism_pairs import load,save,write_xyz,PT,stamp
BOHR=.529177210903
SOURCE=pathlib.Path('/home/Wentao/Jingyuan/Houk_Transition_Metal_Catalysis_Articles/_mechanism_pairs_v1/endpoint_cache/REACTION_17a9a5e5f218ddea0e88f5ee/result.json')

def calculator(n,x):
 c=Calculator('GFN2-xTB',np.array([PT.GetAtomicNumber(s) for s in n['symbols']]),np.array(x)/BOHR,charge=0,uhf=0);c.add('spin-polarization',1.);c.set('verbosity',0);c.set('save-integrals',True);c.set('max-iter',1000);c.set('accuracy',.05);return c

def spin_metrics(c,r):
 P=np.array(r.get('density-matrix'));S=np.array(r.get('overlap-matrix'));amap=np.array(c.get('shell-map'))[np.array(c.get('orbital-map'))];spin=np.bincount(amap,weights=np.diag(P[0]@S)-np.diag(P[1]@S),minlength=70);f=np.array(r.get('orbital-occupations'));nel=f.sum(axis=1);s2=float((nel[0]-nel[1])**2/4+nel.sum()/2-np.trace(P[0]@S@P[1]@S))
 return {'spin':spin.tolist(),'net_spin':float(spin.sum()),'alpha_beta_electrons':nel.tolist(),'density_maxdiff':float(np.abs(P[0]-P[1]).max()),'spin_L1':float(np.abs(spin).sum()),'Ru_spin':float(spin[0]),'C32_spin':float(spin[31]),'C30_spin':float(spin[29]),'opposite_Ru_C32':bool(spin[0]*spin[31]<-.01),'BS_nonzero':bool(np.abs(spin).sum()>.2 and np.abs(P[0]-P[1]).max()>1e-4 and abs(spin.sum())<1e-5),'S2_density_estimate':s2,'fractional_occupation_measure':float(np.sum(f*(1-f))),'S2_estimate_scope':'Idempotent-determinant expression at finite-temperature occupations; diagnostic only, not spin-pure state validation.'}

def seed_file(c,default,out,pattern,amplitude,polarity=1):
 default.save(str(out/'default.npz'))
 with np.load(out/'default.npz') as f:data={k:f[k].copy() for k in f.files}
 shells=np.array(c.get('shell-map'));ell=np.array(c.get('angular-momenta'));moment=np.zeros(len(shells))
 def atom_moment(atom,value,l):
  ids=np.flatnonzero((shells==atom)&(ell==l))
  if not len(ids):ids=np.flatnonzero(shells==atom)
  moment[ids]=value/len(ids)
 atom_moment(0,polarity*amplitude,2)
 if pattern=='Ru_C32':atom_moment(31,-polarity*amplitude,1)
 elif pattern=='Ru_C30':atom_moment(29,-polarity*amplitude,1)
 elif pattern=='Ru_substrate':
  for i,w in [(31,.65),(29,.20),(48,.15)]:atom_moment(i,-polarity*amplitude*w,1)
 else:raise ValueError(pattern)
 assert abs(moment.sum())<1e-10
 data['tblite0_qsh'][:,1]=-moment;data['tblite0_qat'][:,1]=-np.bincount(shells,weights=moment,minlength=70)
 # Core charge channel/electron counts unchanged. Only initialize spin potential;
 # subsequent SCC updates populations freely, with no local-spin constraint.
 path=out/'seed.npz'
 with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_STORED,allowZip64=False) as z:
  for key,a in data.items():
   stream=io.BytesIO();np.lib.format.write_array(stream,np.asfortranarray(a),allow_pickle=False);z.writestr(key+'.npy',stream.getvalue())
 r=Result();r.load(str(path));return r

def screen_one(task):
 pattern,amp,polarity,outbase=task;name=pattern+'_'+str(amp).replace('.','p')+('_mirror' if polarity<0 else '');out=pathlib.Path(outbase)/name;out.mkdir(parents=True,exist_ok=True);n=load(SOURCE);x=np.array(n['source_coordinates_angstrom']);started=time.monotonic();data={'name':name,'pattern':pattern,'amplitude':amp,'polarity':polarity,'q':0,'uhf':0,'source_geometry_unchanged':True,'local_spins_constrained_during_SCC':False}
 try:
  c=calculator(n,x);default=c.singlepoint();r=seed_file(c,default,out,pattern,amp,polarity);r=c.singlepoint(r);first=spin_metrics(c,r);E1=float(r.get('energy'));r=c.singlepoint(r);second=spin_metrics(c,r);r=c.singlepoint(r);third=spin_metrics(c,r);E3=float(r.get('energy'));r.save(str(out/'converged.npz'));data.update(status='ok',first_metrics=first,metrics=third,energy_Ha=E3,repeat_energy_change_Ha=E3-E1,repeat_spin_maxchange=float(np.max(np.abs(np.array(first['spin'])-third['spin']))))
 except Exception as exc:data.update(status='failed',error=repr(exc))
 data['elapsed_s']=time.monotonic()-started;save(out/'screen.json',data)
 for f in ['default.npz','seed.npz']:(out/f).unlink(missing_ok=True)
 return data

def optimize(screen_path,outbase,restart_policy='warm',maxiter=2000):
 screen_path=pathlib.Path(screen_path);item=load(screen_path);assert item['status']=='ok' and item['metrics']['BS_nonzero'];name=item['name']+('_source_each_eval' if restart_policy=='source_each_eval' else '')+(f'_maxiter{maxiter}' if maxiter!=2000 else '');out=pathlib.Path(outbase)/name;out.mkdir(parents=True,exist_ok=True);n=load(SOURCE);x=np.array(n['source_coordinates_angstrom']);fixed=n['optimization']['frozen_indices_0based'];free=np.array([i for i in range(70) if i not in fixed]);c=calculator(n,x);r=Result();r.load(str(screen_path.parent/'converged.npz'));calls=0;history=[];started=time.monotonic();initial=None;accepted=[];last_v=None
 def fun(v):
  nonlocal r,calls,initial,last_v
  y=x.copy();y[free]=v.reshape(-1,3);c.update(positions=y/BOHR)
  if restart_policy=='source_each_eval':
   r=Result();r.load(str(screen_path.parent/'converged.npz'))
  r=c.singlepoint(r);energy=float(r.get('energy'));g=np.array(r.get('gradient'))/BOHR;calls+=1
  if initial is None:initial=energy
  last_v=v.copy();metric=spin_metrics(c,r);history.append({'call':calls,'E_Ha':energy,'distance_A':float(np.linalg.norm(y[29]-y[31])),'BS_nonzero':metric['BS_nonzero'],'spin_L1':metric['spin_L1'],'Ru_spin':metric['Ru_spin'],'C32_spin':metric['C32_spin'],'net_spin':metric['net_spin']})
  if calls%20==0:
   row={'calls':calls,'E_Ha':energy,'C30_C32_A':history[-1]['distance_A'],'max_gradient_Ha_per_A':float(np.abs(g[free]).max()),'BS_nonzero':metric['BS_nonzero'],'spin_L1':metric['spin_L1'],'Ru_spin':metric['Ru_spin'],'C32_spin':metric['C32_spin'],'elapsed_s':time.monotonic()-started};save(out/'progress.json',row);save(out/'checkpoint.json',{'coordinates_angstrom':y.tolist(),**row});r.save(str(out/'checkpoint.npz'));print(json.dumps(row),flush=True)
  return energy,g[free].ravel()
 def callback(v):
  if last_v is None or not np.array_equal(v,last_v):fun(v)
  row=copy.deepcopy(history[-1]);y=x.copy();y[free]=v.reshape(-1,3);row['coordinates_angstrom']=y.tolist();accepted.append(row)
 v0=x[free].ravel();E,g=fun(v0);k=int(np.argmax(np.abs(g)));h=1e-4;vp=v0.copy();vp[k]+=h;Ep,_=fun(vp);vp[k]-=2*h;Em,_=fun(vp);gradient_check={'analytic_Ha_per_A':float(g[k]),'finite_difference_Ha_per_A':(Ep-Em)/(2*h),'absolute_error':float(abs(g[k]-(Ep-Em)/(2*h)))};assert gradient_check['absolute_error']<2e-4,gradient_check
 opt=minimize(fun,v0,jac=True,method='L-BFGS-B',callback=callback,options={'gtol':1e-4,'ftol':1e-13,'maxiter':maxiter,'maxls':40});y=x.copy();y[free]=opt.x.reshape(-1,3);E,g=fun(opt.x);before_repeat=spin_metrics(c,r);r=c.singlepoint(r);metrics=spin_metrics(c,r);maxg=float(np.abs(g).max());converged=bool(maxg<5e-4 and np.isfinite(E));data={'name':name,'q':0,'uhf':0,'nominal_multiplicity':1,'initial_seed':item,'final_metrics':metrics,'final_repeat_spin_maxdiff':float(np.max(np.abs(np.array(before_repeat['spin'])-metrics['spin']))),'optimization_converged':converged,'scipy_success':bool(opt.success),'message':str(opt.message),'max_free_gradient_Ha_per_A':maxg,'energy_initial_Ha':initial,'energy_final_Ha':float(r.get('energy')),'C30_C32_A':float(np.linalg.norm(y[29]-y[31])),'coordinates_angstrom':y.tolist(),'frozen_indices_0based':fixed,'fixed_max_displacement_A':float(np.linalg.norm(y[fixed]-x[fixed],axis=1).max()),'BS_retained_at_all_evaluations':all(z['BS_nonzero'] for z in history),'BS_retained_at_accepted_steps':all(z['BS_nonzero'] for z in accepted),'gradient_check':gradient_check,'function_evaluations':calls,'accepted_steps':accepted,'evaluation_history':history,'elapsed_s':time.monotonic()-started,'source_DFT_OSS_reproduced':False,'scope':'Sz0 spGFN2 diagnostic started from a BS candidate; final BS identity is given by final_metrics; not validation of source DFT wavefunction or exact singlet','created_utc':stamp()};save(out/'result.json',data);r.save(str(out/'final_wavefunction.npz'))
 data['restart_policy']=restart_policy;save(out/'result.json',data)
 if converged:write_xyz(out/f'Int3_BS_{name}__q+0__M1.xyz',n['symbols'],y.tolist(),'Int3 BS-spGFN2 diagnostic; q0 uhf0; exact12 fixed atoms; no local spin restraints; not source DFT state validation')
 print(json.dumps({k:data[k] for k in ['name','optimization_converged','C30_C32_A','BS_retained_at_accepted_steps','elapsed_s']}),flush=True)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('phase',choices=['screen','optimize']);ap.add_argument('--output',type=pathlib.Path,required=True);ap.add_argument('--screen-path',type=pathlib.Path);ap.add_argument('--restart-policy',choices=['warm','source_each_eval'],default='warm');ap.add_argument('--maxiter',type=int,default=2000);args=ap.parse_args()
 if args.phase=='optimize':optimize(args.screen_path,args.output,args.restart_policy,args.maxiter);return
 from concurrent.futures import ProcessPoolExecutor
 from batch_resources import auto_worker_count
 tasks=[(p,a,pol,str(args.output)) for p in ['Ru_C32','Ru_C30','Ru_substrate'] for a in [.2,.8,1.5] for pol in [1,-1]];rows=[]
 with ProcessPoolExecutor(max_workers=auto_worker_count(len(tasks))) as pool:
  for row in pool.map(screen_one,tasks):rows.append(row);save(args.output/'screen_report.json',rows);print(json.dumps({k:row.get(k) for k in ['name','status','energy_Ha','error']}),flush=True)
if __name__=='__main__':main()
