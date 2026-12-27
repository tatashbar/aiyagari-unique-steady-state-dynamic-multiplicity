"""Recompute from the given primitives. No log file is an input."""
import subprocess, sys
from pathlib import Path
if not __debug__: raise RuntimeError("Enable assertions")
base=Path(__file__).resolve().parent
for name in ('algebra','unique','local','review_check','aggregates','welfare'):
    print('\nCHECK', name, flush=True)
    subprocess.run([sys.executable, '-B',str(base/'certificates'/(name+'.py'))],check=True)
print('\nAll checks passed. welfare imports transition, which verifies the limiting cycle first.')
