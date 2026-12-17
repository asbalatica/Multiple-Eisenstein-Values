"""Contract the S and U path equations before solving for higher slots.

Run from a source checkout with Sage Python. This is a second calculation
of the scalar elliptic endpoint equations, using the group-like series.
For a diagonal invariant, the top unknown enters with coefficients 2 and 3
in S^2 and U^3. Thus twice the latter minus three times the former uses
only proper contiguous subwords, including their products.
"""
from functools import cache
from time import perf_counter
from math import prod
from sys import argv, path
from build_tables import ROOT
path.insert(0, str(ROOT))
from sage.all import QQ
from mev import invariants
from mev.linear import Echelon, add
from mev.algebra import E, costs
from mev.reduction import _decode, _table_at, _presented_word
from mev.zetas import phi_dict
from mev._kernels import equations as eq
from mev._kernels.common import compositions
from mev.dual import _contraction


def signed(u,x):
    out = eq.zero
    for m,c in x:
        a = eq.phase(("E",u))-sum(map(eq.phase,m))
        v = eq.one*c*eq.sign(a)
        for atom in m:
            v *= eq.atom(atom)
        out += v
    return out


def equations(get,ks):
    @cache
    def part(v,h,g):
        t = get(v,h,len(v)==len(ks))
        return t if g==eq.Id else eq.action(t,v,g)
    out = {}
    for i in range(len(ks)+1):
        for j in range(i,len(ks)+1):
            eq.addto(out,eq.tensor(part(ks[:i],"U",eq.U2),
                                   part(ks[i:j],"U",eq.U),part(ks[j:],"U",eq.Id)),2)
        if 0<i<len(ks):
            eq.addto(out,eq.tensor(part(ks[:i],"S",eq.S),part(ks[i:],"S",eq.Id)),-3)
    part.cache_clear()
    for j,g in enumerate(invariants(ks)):
        y = sum((c*out[s] for s,c in _contraction(ks,g).items() if s in out),eq.zero)
        if not y:
            continue
        keys = {x:k for k,x in eq.symbols.items()}
        parts = [eq.zero,eq.zero]
        for m,c in zip(y.monomials(),y.coefficients()):
            parity=sum(eq.phase(keys[a])*int(m.degree(a)) for a in m.variables())%2
            parts[parity]+=c*m
        for p,z in enumerate(parts):
            if not z:
                continue
            u = ((4,1),) if p else ()
            row = next(eq.real_rows({u:z}))[1]
            x = E.zero()
            for labels,c in row:
                x += QQ(c)*E.prod(E._atom(*k) for k in labels)
            v = phi_dict(x)
            if v:
                yield j,p,v


def check(W=20,lengths=(4,5,6)):
    eq.initialize(180)
    t=perf_counter()
    known = {u:signed(u,_presented_word(u)) for w in range(16,W+1,2) for u in _table_at(w)}
    get=eq.primitive_data(known)
    print("known",len(known),len(eq.symbols),flush=True)
    p,high,low=Echelon(),Echelon(),Echelon()
    keep=[]
    for n in lengths:
        for w in range(W+4,2*W-4*(n-2)+1,2):
            for ks in compositions(w,n):
                if w-min(ks[0],ks[-1])!=W or ks[::-1]<ks or not invariants(ks):
                    continue
                for j,parity,row in equations(get,ks):
                    if not p.insert(row,len(p))[0]:
                        continue
                    print("rank",len(p),ks,j,parity,len(row),flush=True)
                    outside={m:c for m,c in row.items() if costs(m)[0]>W or costs(m)[1]>3}
                    ok,a=high.insert(outside,len(keep))
                    if ok:
                        keep.append(row)
                    else:
                        rem=dict(row)
                        for i,c in a.items():
                            add(rem,keep[i],-c)
                        if low.insert(rem,len(low))[0]:
                            print("new low rank",len(low),ks,j,parity,str(rem)[:240],flush=True)
                print("done",ks,round(perf_counter()-t,1),flush=True)
        print("length",n,"rank",len(p),"low",len(low),flush=True)


if __name__=="__main__":
    check(int(argv[1]),tuple(map(int,argv[2:])))
