"""Two-b coefficients of the proved associator comparison, in real periods.

This script takes the b-degree two subsystem before forming any matrix in
higher depths. Only all-one doubles, their shuffles, and single values enter.
"""
from time import perf_counter
from pathlib import Path
from math import factorial
import sys
from build_tables import ROOT, write
sys.path.insert(0,str(ROOT))
from sage.all import QQ
from mev._kernels import equations as eq
from mev._kernels.common import dims
from mev.algebra import E, MEV
from mev.reduction import _decode, single, ambient
from mev.linear import Echelon, add, combine
from mev.numeric import _value


def encode(x):
    return [(m,str(c)) for m,c in sorted(x)]


def run(W):
    start = perf_counter()
    eq.initialize(max(192,W*W))
    eq.prepare(W,verbose=False,max_depth=2)
    known = {}
    result = []
    for w in range(4,W+1,2):
        for q in (1,2):
            u = ((w,w-q),)
            known[u] = eq.from_real(u,single(*u[0]))
        if w<8:
            continue
        # The unknowns are the real all-one Lyndon pairs a < b.
        # Reflect the endpoints before using shuffle on the reverse order.
        for a in range(4,w-3,2):
            b = w-a
            u = ((b,b-1),(a,a-1))
            c = single(a,1)*single(b,1)
            if a==b:
                x = c/2
            elif a<b:
                x = MEV(a,b,1,1)
            else:
                x = c-MEV(b,a,1,1)
            known[u] = eq.from_real(u,(-1)**(w//2)*x)
        piv = Echelon()
        values = []
        for j in range(1,w+1):
            v = 'a'*(w-j)+'b'+'a'*(j-1)+'b'
            z = eq.remainder(v,known)
            z += sum((d*known[u] for u,d in eq.top_row(v).items()),eq.zero)
            y = _decode(next(eq.real_rows({():z}))[1])
            row = {m[0][1]:c for m,c in y if m and m[0][0]=="E"}
            rhs = E._from_dict({m:-c for m,c in y if not m or m[0][0]!="E"})
            ok,a = piv.insert(row,len(values))
            if ok:
                values.append(rhs)
            elif not (rhs-combine(values,a)).is_formally_zero():
                raise ArithmeticError((w,v,"inconsistent two-b equation",rhs-combine(values,a)))
        rank = (w//2-3)//2-dims(w-2)
        assert len(piv)==rank,(w,len(piv),rank)
        solved = {}
        for a in range(4,w-3,2):
            b = w-a
            u = ((a,1),(b,1))
            v = u[::-1]
            if a<b:
                rest,coeff = piv.clear({u:1})
                x = combine(values,coeff)+E.sum(c*MEV(t) for t,c in rest.items())
            elif a==b:
                x = single(a,1)**2/2
            else:
                x = single(a,1)*single(b,1)-solved[v]
            solved[u] = x
            if w<=20:
                assert not ambient(MEV(u)-x), (u,x)
            else:
                result.append((u,encode(x)))
            err = abs(_value(MEV(u)-x,645,135))
            assert err<1e-98,(u,err)
        print(w,rank,dims(w-2),round(perf_counter()-start,2),"s",flush=True)
    write("pairs%d"%W,result)


if __name__=="__main__":
    run(int(sys.argv[1]) if len(sys.argv)>1 else 44)
