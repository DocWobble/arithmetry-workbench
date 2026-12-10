"""Reproduce core results; full reference compilation is optional."""
from pathlib import Path
import os, sys, json, subprocess, argparse
p=Path(__file__).parent
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
sys.path.insert(0,str(p/'native'))
from tt import TT
from solve import native, offnode_check, reference_check
parser=argparse.ArgumentParser();parser.add_argument('--recompute',action='store_true');parser.add_argument('--browser',action='store_true');a=parser.parse_args()
rng=np.random.default_rng(11)
v=[rng.normal(size=(7,3)) for i in range(3)];u=TT.cp(v,[1.,-.7,.2]);z=TT.sep(*[rng.normal(size=7) for i in range(3)])
assert np.allclose(u.round(1e-13).dense(),u.dense(),atol=1e-12)
assert np.allclose(u.add(z).dense(),u.dense()+z.dense(),atol=1e-12)
assert np.allclose(u.mul(z).dense(),u.dense()*z.dense(),atol=1e-12)
assert np.allclose(u.mode(np.eye(7)*2,1).dense(),2*u.dense(),atol=1e-12)
m0,_,_=native(n=9,amp=0);offnode_check(m0);assert m0['peakPsi']==1 and m0['offnodeMax']==0
m=json.loads((p/'native/native.json').read_text());assert m['relativeReferenceError']<1e-7 and m['offnodeMax']<m['target']
# Recheck archived TT expression on independent points without relying on the archived residual.
archived=m['offnodeMax'];offnode_check(m);assert abs(m['offnodeMax']-archived)<1e-11
if a.recompute:
    m,u,Q=native(n=39);offnode_check(m);reference_check(m,u,Q);assert m['offnodeMax']<1e-5 and m['relativeReferenceError']<1e-7
    subprocess.run(['node','adaptive_test.js'],cwd=p,check=True)
    subprocess.run([sys.executable,'reference.py'],cwd=p,check=True)
    subprocess.run(['node','arithmetry_3plus1/validate.js','arithmetry_3plus1/demo.json','arithmetry_3plus1/demo_strong.json','arithmetry_3plus1/demo_zero.json','arithmetry_3plus1/demo_frozen.json'],cwd=p,check=True)
    subprocess.run([sys.executable,'build_release.py'],cwd=p,check=True)
if a.browser:subprocess.run([sys.executable,'browser_test.py'],cwd=p,check=True)
print('PASS: TT arithmetic, zero field, native off-node residual'+(', recomputed references' if a.recompute else '')+(', browser' if a.browser else ''))
