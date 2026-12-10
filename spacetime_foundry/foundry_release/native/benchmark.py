import json,time
from pathlib import Path
import numpy as np
from tt import TT
p=Path(__file__).parent/'native.json';m=json.loads(p.read_text());t=TT(*[np.array(c) for c in m['cores']]);d=t.dense();n=m['n'];L=m['L'];rng=np.random.default_rng(113);xyz=rng.uniform(-L,L,(4096,3));b=[np.sqrt(2/(n+1))*np.sin(np.pi*(xyz[:,i,None]+L)*np.arange(1,n+1)/(2*L)) for i in range(3)]
def dense():return np.einsum('pi,ijk,pj,pk->p',b[0],d,b[1],b[2],optimize=True)
def fact():return t.values(*b)
a=fact();z=dense();assert max(abs(a-z))<1e-12
r={}
for name,fn in [('dense',dense),('factorized',fact)]:
    elapsed=[]
    for _ in range(5):
        s=time.perf_counter();fn();elapsed.append(time.perf_counter()-s)
    r[name+'MedianSeconds']=float(np.median(elapsed));r[name+'TrialsSeconds']=elapsed
r.update(events=len(xyz),maxAbsDifference=float(max(abs(a-z))),speedup=r['denseMedianSeconds']/r['factorizedMedianSeconds']);print(r);m['queryBenchmark']=r;p.write_text(json.dumps(m,separators=(',',':')))
