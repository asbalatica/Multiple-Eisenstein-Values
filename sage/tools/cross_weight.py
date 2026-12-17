"""Eliminate target-weight columns to get identities at lower weights."""
import sys
from pathlib import Path
from build_tables import ROOT, write
sys.path.insert(0,str(ROOT))
from mev._kernels import equations as eq
from mev.reduction import _table_at
from mev.algebra import weight

def compute(W, depth, source):
    eq.initialize(192)
    eq.prepare(W, max_depth=depth)
    known = {}
    for w in range(16,W,2):
        known.update((u,eq.from_real(u, v)) for u,v in _table_at(w,cross=w<W-2).items())
    print("known", len(known),flush=True)
    extra=[]
    probes=(v for v in (source/"results"/("probes-%d.txt"%W)).read_text().split()
            if v.count("b")<=depth)
    eq.higher(W,known,probes,extra=extra,partial=True)
    result = []
    labels = {x:k for k,x in eq.symbols.items()}
    for z in extra:
        m = z.monomials()[0]
        parity = sum(eq.phase(labels[x])*int(m.degree(x)) for x in m.variables()) % 2
        u = ((4,1),) if parity else ()
        result.append(next(eq.real_rows({u:z}))[1])
    if result:
        write("relations%d"%W, result)
    print("exported",W,len(result),flush=True)

if __name__=="__main__":
    compute(int(sys.argv[1]),int(sys.argv[2]),ROOT.parent/"mev-bounds")
