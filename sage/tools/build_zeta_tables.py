"""Cache Sage's changes of basis through 16. Use build_cuts.py for 17 and 18."""
import gzip
import json
from pathlib import Path
from time import perf_counter

from sage.all import QQ
from sage.modular.multiple_zeta import (B_data, extend_multiplicative_basis,
    phi_on_basis)
from sage.all import matrix

target = Path(__file__).resolve().parents[1]/"mev"/"data"
for n in range(2, min(17,len(B_data))):
    t = perf_counter()
    basis = list(extend_multiplicative_basis(B_data, n))
    values = [phi_on_basis(b) for b in basis]
    labels = [tuple(map(int, v)) for (a, v) in
              sorted({key for f in values for key in f.monomial_coefficients()})]
    keys = sorted({key for f in values for key in f.monomial_coefficients()})
    A = matrix(QQ, [[f.monomial_coefficients().get(k, 0) for k in keys] for f in values])
    B = A.inverse()
    assert A*B == 1 and len(labels) == len(set(labels))
    # Store the f2-free rows only, specialized to xi(2)=1/24.
    inv = []
    for i, (p, v) in enumerate(keys):
        if p:
            continue
        terms = []
        for j, b in enumerate(basis):
            if B[i,j]:
                q = [list(map(int, u)) for u in b if tuple(u) != (2,)]
                terms.append((q, str(B[i,j]/24**(len(b)-len(q)))))
        inv.append((labels[i], terms))
    phi = []
    for b, f in zip(basis, values):
        if len(b) == 1:
            phi.append((list(map(int,b[0])), [(list(map(int,v)), str(c/24**int(p)))
                              for (p,v),c in f]))
    result = {"n": n, "basis": [list(map(int, v)) for v in B_data[n]],
              "inverse": inv, "phi": phi}
    path = target/("sage-zeta-%02d.json.gz" % n)
    path.write_bytes(gzip.compress(json.dumps(result,separators=(",",":")).encode(), mtime=0))
    print(n, len(inv), len(basis), round(perf_counter()-t,2), flush=True)
