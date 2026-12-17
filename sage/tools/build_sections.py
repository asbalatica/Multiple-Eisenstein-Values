"""Build the optional rational two- and three-letter sections.

Run under Sage's Python after build_zeta_tables.py and build_cuts.py.
No numerical relation is used to construct a section. Numerical checks
compare its explicit lifts against ordinary convergent multizetas.
"""
from pathlib import Path
from time import perf_counter
from hashlib import sha256
import gzip
import sys

from build_tables import ROOT, write, DATA
sys.path.insert(0,str(ROOT))
from sage.all import QQ
from sage.modular.multiple_zeta import B_data
from mev.algebra import E, xi, fword
from mev.low_depth import (pair_section,triple_section,_pairs,_odd_words,
                           _odd_projection, _rational_parts)
from mev.zetas import _zeta, phi
from mev.numeric import _value


def encode(expr):
    return [(m,str(c)) for m,c in sorted(expr)]


def run(nmax):
    start = perf_counter()
    for n in range(19,nmax+1):
        build = pair_section if n%2==0 else triple_section
        inverse, corrections = build.__wrapped__(n)
        vectors = _pairs(n) if n%2==0 else _odd_words(n,3)
        assert set(inverse)==set(vectors)
        for u in vectors:
            assert phi(inverse[u]).is_identical(fword(u)),u
        rows = []
        for u in vectors:
            y = _zeta(u)
            rows.append((u,[(q,str(c)) for q,c in sorted(y.items())]))
            x = xi(u)-xi(u).as_multizeta()
            assert abs(_value(x,390,90))<1e-88,u
        projection = (_odd_projection if n%2 else _rational_parts)(n)
        tab = {"basis":[[list(map(int,v)) for v in r] for r in B_data[:18]],
               "cuts":sha256(gzip.decompress((DATA/"cuts18.json.gz").read_bytes())).hexdigest(),
               "inverse":[(v,encode(x)) for v,x in inverse.items()],
               "correction":[(v,encode(x)) for v,x in corrections.items()],
               "projection":[(v,str(b)) for v,b in projection.items()],
               "phi":rows}
        write("section-%02d"%n,tab)
        print(n,len(inverse),len(corrections),round(perf_counter()-start,2),"s",flush=True)


if __name__=="__main__":
    run(int(sys.argv[1]) if len(sys.argv)>1 else 29)
