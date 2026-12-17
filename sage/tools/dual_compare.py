"""Check the logarithmic endpoints on proper contiguous periods at cutoff W."""
from time import perf_counter
from pathlib import Path
from sys import argv, path
from build_tables import ROOT, write
path.insert(0,str(ROOT))
from mev import dual_endpoint_relations, invariants
from mev.algebra import E, weight
from mev.reduction import _table_at, single
from mev._kernels.common import compositions
from mev.linear import Echelon
from mev.zetas import phi_dict

def check(W, start=None, stop=None):
    known={}
    p = Echelon()
    for w in range(16,W+1,2):
        known.update(_table_at(w))
    def value(u):
        return single(*u[0]) if len(u)==1 else known[u]
    result = []
    def test(ks):
        for j,eq in enumerate(dual_endpoint_relations(ks,periods=value)):
            for parity,z in enumerate(eq):
                if not z.support():
                    continue
                row = phi_dict(z)
                if row and p.insert(row,len(p))[0]:
                    print('independent',len(p),ks,j,parity,len(row),
                          str(E._from_dict(row))[:220],flush=True)
                    result.append((ks,j,parity,[(m,str(c)) for m,c in z]))
    now = perf_counter()
    for w in range(start or W+4,(stop or 2*W-8)+1,2):
        for ks in compositions(w,4):
            if w-min(ks[0],ks[-1])!=W or ks[::-1]<ks or not invariants(ks):
                continue
            test(ks)
            print(ks,round(perf_counter()-now,2),'s',flush=True)
    if result:
        write('endpoints%d'%W,result)
    print('endpoints',W,len(result),flush=True)

if __name__=='__main__':
    check(*map(int,argv[1:]))
