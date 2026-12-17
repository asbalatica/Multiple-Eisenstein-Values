"""Run in a new Sage Python process. Derive exact higher comparison rows."""
import argparse
import sys
from pathlib import Path

from build_tables import ROOT, write
sys.path.insert(0,str(ROOT))
from mev._kernels import equations as eq
from mev.reduction import _comparison16
from mev.algebra import weight

def build(W, source):
    eq.initialize(max(80,2**(W//2-3)))
    eq.prepare(W)
    known = {u:eq.from_real(u,x) for u,x in _comparison16().items()}
    for w in range(18, W+1, 2):
        f = source/"results"/("probes-%s.txt"%w)
        if f.exists():
            probes = f.read_text().split()
        else:
            probes = (u for b in range(2, w//2+1) for u in eq.abwords(w+1,b))
        extra = []
        free = eq.higher(w, known, probes, extra=extra)
        if extra:
            print("cross-weight equations",w,len(extra),flush=True)
            for k, x in eq.symbols.items():
                if k[0] == "E":
                    print(x,k)
            for row in extra[:5]:
                print("relation",str(row)[:1000],flush=True)
            # Store the real residuals, which are exact identities with
            # zero left-hand side. Even and odd signed variables do not mix.
            rel = []
            for z in extra:
                labels = {x:k for k,x in eq.symbols.items()}
                m = z.monomials()[0]
                parity = sum(eq.phase(labels[x])*int(m.degree(x)) for x in m.variables()) % 2
                u = ((4,1),) if parity else ()
                rel.append(next(eq.real_rows({u:z}))[1])
            write("relations%d"%w, rel)
        rows = list(eq.real_rows({u:v for u,v in known.items() if weight(u)==w}))
        write("comparison%d"%w, rows)
        print("exported",w,len(rows),flush=True)

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("W", type=int)
    parser.add_argument("--source", type=Path, default=ROOT.parent/"mev-bounds")
    args = parser.parse_args()
    build(args.W, args.source)
