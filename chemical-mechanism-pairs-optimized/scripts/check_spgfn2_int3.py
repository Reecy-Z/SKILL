#!/usr/bin/env python3
"""Same-backend GFN2/spGFN2 Int3 geometry diagnostics, never a source-state relabel."""
import sys,os,json,time,pathlib,argparse
import numpy as np
from scipy.optimize import minimize
from tblite.interface import Calculator
from mechanism_pairs import load,save,write_xyz,PT,stamp
BOHR=0.529177210903

def main():
 ap=argparse.ArgumentParser();ap.add_argument('mode',choices=['GFN2_M1','spGFN2_M1','spGFN2_M3']);ap.add_argument('--output',type=pathlib.Path,required=True);args=ap.parse_args();out=args.output/args.mode;out.mkdir(parents=True,exist_ok=True)
 source=pathlib.Path('/home/Wentao/Jingyuan/Houk_Transition_Metal_Catalysis_Articles/_mechanism_pairs_v1/endpoint_cache/REACTION_17a9a5e5f218ddea0e88f5ee/result.json');native=load(source);symbols=native['symbols'];x=np.array(native['source_coordinates_angstrom']);fixed=native['optimization']['frozen_indices_0based'];free=np.array([i for i in range(len(x)) if i not in fixed]);Z=np.array([PT.GetAtomicNumber(s) for s in symbols]);uhf=2 if args.mode.endswith('M3') else 0;polarized=args.mode.startswith('sp');calc=Calculator('GFN2-xTB',Z,x/BOHR,charge=0,uhf=uhf);calc.set('verbosity',0);calc.set('accuracy',.05);calc.set('max-iter',1000);calc.set('save-integrals',True)
 if polarized:calc.add('spin-polarization',1.)
 result=None;calls=0;started=time.monotonic();initial=None;history=[]
 def energy_gradient(v):
  nonlocal result,calls,initial
  y=x.copy();y[free]=v.reshape(-1,3);calc.update(positions=y/BOHR);result=calc.singlepoint(result);energy=float(result.get('energy'));grad=np.array(result.get('gradient'))/BOHR;calls+=1
  if initial is None:initial=energy
  if calls%20==0:
   row={'calls':calls,'energy_Ha':energy,'C30_C32_A':float(np.linalg.norm(y[29]-y[31])),'max_free_gradient_Ha_per_A':float(np.abs(grad[free]).max()),'elapsed_s':time.monotonic()-started};history.append(row);save(out/'progress.json',row);save(out/'checkpoint.json',{'coordinates_angstrom':y.tolist(),**row});print(json.dumps(row),flush=True)
  return energy,grad[free].ravel()
 v0=x[free].ravel();E,g=energy_gradient(v0);k=int(np.argmax(np.abs(g)));h=1e-4;v=v0.copy();v[k]+=h;Ep,_=energy_gradient(v);v[k]-=2*h;Em,_=energy_gradient(v);fd=(Ep-Em)/(2*h);gradient_check={'component':k,'analytic_Ha_per_A':float(g[k]),'finite_difference_Ha_per_A':float(fd),'absolute_error':abs(fd-g[k])};assert abs(fd-g[k])<2e-4,gradient_check
 opt=minimize(energy_gradient,v0,jac=True,method='L-BFGS-B',options={'maxiter':2000,'maxls':40,'ftol':1e-13,'gtol':1e-4});y=x.copy();y[free]=opt.x.reshape(-1,3);Ef,gf=energy_gradient(opt.x);maxgrad=float(np.abs(gf).max());converged=bool(maxgrad<5e-4 and np.isfinite(Ef));density=np.array(result.get('density-matrix'));spin=None;spin_channels_equal=None
 if polarized:
  overlap=np.array(result.get('overlap-matrix'));mapping=np.array(calc.get('shell-map'))[np.array(calc.get('orbital-map'))];population=np.diag(density[0]@overlap)-np.diag(density[1]@overlap);spin=np.bincount(mapping,weights=population,minlength=len(x));spin_channels_equal=bool(np.max(np.abs(density[0]-density[1]))<1e-10)
 data={'mode':args.mode,'q':0,'multiplicity':uhf+1,'uhf':uhf,'spin_polarization_enabled':polarized,'source_open_shell_singlet_reproduced':False,'triplet_is_proxy_not_source_replacement':uhf==2,'runtime':'isolated official tblite0.7.0 with D4','optimizer':'SciPy L-BFGS-B; exact Cartesian frozen atom mask','converged':converged,'scipy_success':bool(opt.success),'scipy_message':str(opt.message),'max_free_gradient_Ha_per_A':maxgrad,'initial_energy_Ha':initial,'final_energy_Ha':Ef,'energy_change_kcal_mol':(Ef-initial)*627.509474,'C30_C32_before_A':float(np.linalg.norm(x[29]-x[31])),'C30_C32_after_A':float(np.linalg.norm(y[29]-y[31])),'coordinates_angstrom':y.tolist(),'frozen_indices_0based':fixed,'frozen_max_displacement_A':float(np.linalg.norm(y[fixed]-x[fixed],axis=1).max()),'gradient_unit_check':gradient_check,'alpha_beta_density_identical':spin_channels_equal,'atomic_spin_populations':None if spin is None else spin.tolist(),'atomic_spin_sum':None if spin is None else float(spin.sum()),'iterations':int(opt.nit),'calls':calls,'elapsed_s':time.monotonic()-started,'created_utc':stamp(),'history':history}
 save(out/'result.json',data)
 if converged:write_xyz(out/f'Int3_{args.mode}__q+0__M{uhf+1}.xyz',symbols,y.tolist(),f'Int3 diagnostic {args.mode}; q0 M{uhf+1}; source row order; exact same12 atoms fixed; source OSS not established')
 print(json.dumps({k:data[k] for k in ['mode','converged','C30_C32_after_A','alpha_beta_density_identical','atomic_spin_sum','elapsed_s']}),flush=True)
if __name__=='__main__':main()
