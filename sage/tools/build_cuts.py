"""Generate the short multizeta tables by rational regularized double shuffle.

Apply Sage's odd-cut algorithm to its chosen generators, with normalized
Tate letter 1/24.  Solve for all remaining indices in each depth truncation
over QQ.  This also avoids bestappr for the indices needed in comparison.
"""
import sys
from functools import cache
from build_tables import ROOT, write

sys.path.insert(0, str(ROOT))
from sage.all import QQ
from sage.modular.multiple_zeta import B_data, extend_multiplicative_basis
from mev._kernels import equations as eq
from mev._kernels.common import shuffle
from mev.linear import Echelon, add
from mev.zetas import _table

unit = {(): QQ.one()}
values = {(): unit}


def multiply(a, b):
    row = {}
    for p, c in a.items():
        for q, d in b.items():
            add(row, shuffle(p,q), c*d)
    return row


def regular(w):
    out = {}
    for v, c in eq.regular(w).items():
        add(out, values[v], c)
    return out


def phi_generator(v):
    if len(v) == 1:
        return {v: QQ.one()}
    w = eq.bits(v)
    ends = '0'+w+'1'
    out = {}
    for k in range(3, len(w), 2):
        for start in range(len(w)-k+1):
            stop = start+k
            l, r = ends[start], ends[stop+1]
            if l==r:
                continue
            cut = w[start:stop]
            if l=='1':
                cut = cut[::-1]
            co = regular(cut).get((k,),0)*(-1 if l=='1' else 1)
            if co:
                for u,c in regular(w[:start]+w[stop:]).items():
                    add(out,{(k,)+u:co*c})
    return out


def expand(p, n, atoms):
    out = {}
    for mon, c in zip(p.monomials(),p.coefficients()):
        y = unit
        a = n
        for x in mon.variables():
            v = atoms[x]
            j = int(mon.degree(x))
            a -= j*sum(v)
            for i in range(j):
                y = multiply(y,values[v])
        add(out,y,c*eq.sign(a))
    return out


def product_row(m):
    y = unit
    for u in m:
        y = multiply(y,values[eq.canon(u)])
    return y


def inverse(n, gens):
    rows = Echelon(lambda q: sum(q))
    basis = []
    for m in gens:
        mon = tuple(tuple(map(int, u)) for u in m)
        y = product_row(mon)
        if rows.insert(y,len(rows))[0]:
            basis.append(mon)
    inv = []
    for q in sorted(rows.pivots):
        if sum(q)!=n:
            continue
        residual, b = rows.clear({q:1})
        if residual:
            continue
        terms = []
        for i,c in sorted(b.items()):
            m = tuple(u for u in basis[i] if u!=(2,))
            terms.append((m,str(c/24**(len(basis[i])-len(m)))))
        inv.append((q, terms))
    print("inverse",n,len(inv),"full rank",len(rows),flush=True)
    return inv


def build():
    eq.initialize(192)
    eq.chosen = [tuple(map(int,u)) for r in B_data[2:13] for u in r if len(u)>1]
    eq.prepare(22,max_depth=5)
    atoms = {x:k[1] for k,x in eq.symbols.items()}
    tab = {}
    for n in range(2,19):
        free = sorted(u for u in atoms.values() if sum(u)==n)
        print("generators",n,free,flush=True)
        for v in free:
            values[v] = phi_generator(v)
        for v,p in eq.Z.items():
            if sum(v)==n:
                values[v] = expand(p,n,atoms)
        if n<=16:
            for v,y in _table(n)[0].items():
                assert values[eq.canon(v)]==y,(v,values[eq.canon(v)],y)
        if n<17:
            continue
        if n==17:
            m = extend_multiplicative_basis(B_data,n)
        else:
            # The truncated system has extra indecomposables in depth four.
            # All lower weights are supplied by the native Sage generators.
            m = extend_multiplicative_basis(B_data[:18]+[free],n)
        tab[str(n)] = inverse(n,m)
    tab["phi"] = [(v,[(q,str(c)) for q,c in sorted(row.items())])
                  for v,row in sorted(values.items()) if v and sum(v)<=18]
    tab["basis"] = [[list(map(int,u)) for u in r] for r in B_data[:18]]
    write("cuts18",tab)


if __name__=="__main__":
    build()
