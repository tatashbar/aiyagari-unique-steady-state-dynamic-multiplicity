"""Recompute from the given primitives. No log file is an input."""
import subprocess, sys
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
for name in ('algebra','unique','local','review_check','aggregates','welfare','policy_marginal','benchmark_match'):
    print('\nCHECK', name, flush=True)
    subprocess.run([sys.executable, '-B',str(base/'certificates'/(name+'.py'))],check=True)
for name in ('moments','moments_crosscheck'):
    print('\nCHECK annual',name,flush=True)
    subprocess.run([sys.executable,'-B',str(base/'annual'/(name+'.py'))],check=True)
for name in ('verify_entropy','corridor/check','annual/tail','annual/global_energy'):
    print('\nCHECK',name,flush=True)
    subprocess.run([sys.executable,'-B','-S',str(base/(name+'.py'))],check=True)
for name in ('site_crosscheck','identities','labor','site','stochastic','stoch_constants','high','audit_constants','price','box','fixed_gamma','design_crosscheck'):
    print('\nCHECK curvature',name,flush=True)
    subprocess.run([sys.executable,'-B','-S',str(base/'curvature'/(name+'.py'))],check=True)
for args in [['verify2.py','--others'],['price.py'],['region.py'],['independent.py','.'],['bound2.py'],['bound3.py'],['bound45.py'],['tail45.py'],['gridcheck.py','.'],['local.py'],['local_area.py','.'],['Jbound.py'],['constants.py'],['guard3.py'],['direct3.py'],['direct_check.py','.'],['direct4.py'],['fourth_check.py','.'],['Jnear.py'],['higher_check.py'],['direct5.py'],['five_constants.py'],['cone.py','.','--four'],['implications.py'],['large.py'],['energy.py'],['crosscheck.py','energy.py','.']]:
    print('\nCHECK benchmark',*args,flush=True)
    subprocess.run([sys.executable,'-BS',*args],cwd=base/'benchmark',check=True)
print('\nCHECK four_state second (runs four first)',flush=True)
subprocess.run([sys.executable,'-B',str(base/'four_state'/'second.py')],check=True)
print('\nPASS. All checks used in the proofs. The paper gives the analytical hypotheses and the scope.')
