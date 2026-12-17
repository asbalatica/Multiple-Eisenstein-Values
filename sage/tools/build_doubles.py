"""Extend the verified double reductions incrementally from weight 26."""
import sys
from pathlib import Path
from time import perf_counter
from build_tables import ROOT, write
from fold_doubles import fold

sys.path.insert(0,str(ROOT))
from mev._kernels import double as d
from mev.reduction import _doubles
from mev.linear import Echelon
from mev.algebra import word, weight


def check_transport():
    for k,l in ((4,4),(4,10),(8,6)):
        for p in (1,2,3,5):
            for letters,g in d.hecke_edges(p):
                old=d.atT(k,l,0)
                for z in letters:
                    old=d.compose(k,l,old,d.atS(k,l) if z=="S" else d.atT(k,l,z))
                old=d.actedge(k,l,old,g)
                assert old==d.word(k,l,letters,tail=g)
    print("Hecke transport checked",flush=True)


def run(W):
    t=perf_counter()
    check_transport()
    known, piv, basis, values = {}, Echelon(), [], []
    base,oracle = _doubles(26)
    for w in (0,)+tuple(range(4,W+1,2)):
        raw = {():{d.ONE:d.QQ.one()}} if not w else {
                 (w,s):d.real(d.single(w,s),s) for s in range(1,w)}
        if w>=8:
            pairs,info=d.step(w,known)
            raw.update(pairs)
        rows=[]
        for v in sorted(raw,key=d.order):
            u = word(v)
            ok,co = piv.insert(raw[v],len(basis))
            if ok:
                basis.append(u)
                values.append(raw[v])
            check={}
            for j,c in co.items():
                d.plus(check,values[j],c)
            assert check==raw[v]
            if w<=26:
                assert oracle[u]==co
            else:
                rows.append((u,[(i,str(c)) for i,c in sorted(co.items())]))
        if w==26:
            assert tuple(basis)==base
        if w>26:
            write("double-%d"%w,fold(basis,rows))
        print(w,len(raw),len(basis),round(perf_counter()-t,2),"s",flush=True)

if __name__=="__main__":
    run(int(sys.argv[1]) if len(sys.argv)>1 else 44)
