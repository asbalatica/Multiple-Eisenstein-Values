"""Check the upper presentation and its two final length increments."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from mev import *
from mev.algebra import weight, E
from mev.reduction import _table_at, single
from mev.linear import Echelon
from mev.zetas import phi_dict


def check():
    table = {}
    for w in (16,18,20):
        for u,x in _table_at(w).items():
            if len(u)==1:
                assert x.monomial_coefficients()==single(*u[0]).monomial_coefficients()
            table[u]=x
    assert set(table)==set(words(20,5,True))
    print("Checked indices and singles",len(table),flush=True)
    for w in (14,16,18,20):
        pivots, projected, literal = Echelon(), Echelon(), Echelon()
        for r in range(w//4+1):
            old = len(literal)
            exact = Echelon()
            for u,x in table.items():
                if len(u)!=r or weight(u)>w:
                    continue
                literal.insert(x.monomial_coefficients(),len(literal))
                row = phi_dict(x)
                pivots.insert(row,len(pivots))
                projected.insert({m:c for m,c in row.items()
                                  if any(t=="E" for t,v in m)},len(projected))
                if weight(u)==w:
                    exact.insert(row,len(exact))
            print(w,r,"literal",len(literal),"phi",len(pivots),
                  "expected",calM(w,r).dimension(),"Z projection",len(pivots)-len(projected),
                  "exact upper",len(exact),flush=True)
            if w<=18 or r<=2:
                assert len(pivots)==calM(w,r).dimension()
                assert len(pivots)-len(projected)==Z(w,r).dimension()
            if w==20 and r>=4:
                assert len(literal)-old==calM(w,r).top_dimension()
    print("Presentation checks passed",flush=True)


if __name__=="__main__":
    check()
