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
print('\nPASS. Baseline, policy, matched earnings moments, stationary, capital corridor, tail and global uniqueness certificates.')
