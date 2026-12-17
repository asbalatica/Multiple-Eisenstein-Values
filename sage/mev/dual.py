"""Dual Brunault--Zudilin relations at the elliptic endpoints.

A polynomial slot of weight k has degree k-2. The (i,j) entry of a
strictly upper triangular block matrix belongs to slots i,...,j-1.
Each entry is a tensor, with scalar coefficients in the commutative
polynomial algebra on *signed* Mellin words P(u)=i^sum(s) Lambda(u).
Keeping products as separate factors avoids introducing words of full
length when substituting solved lower periods.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import comb, factorial, prod
from operator import index

from sage.all import QQ, bernoulli

from .algebra import E, MEV, element, word, weight
from .linear import add
from .reduction import single
from ._kernels.equations import S, U, act, coefficient, ix


def _weights(ks):
    ks = tuple(index(k) for k in ks)
    word(tuple((k,1) for k in ks))
    if len(ks)<2:
        raise ValueError("an endpoint relation requires at least two slots")
    return ks


def invariants(weights):
    """All noncrossing bracket monomials of multidegree (k_i-2).

    Each triple (i,j,a) means Omega_{ij}^a with zero-based slot numbers.
    These are the standard monomials for invariants of binary forms.
    """
    ks = _weights(weights)
    def visit(i, stack, edges):
        if i==len(ks):
            if not stack:
                yield tuple((a,b,h) for (a,b),h in sorted(Counter(edges).items()))
            return
        d = ks[i]-2
        left = sum(k-2 for k in ks[i+1:])
        for t in range(min(len(stack),d)+1):
            if len(stack)+d-2*t>left:
                continue
            h = len(stack)-t
            yield from visit(i+1,stack[:h]+(i,)*(d-t),
                             edges+tuple((s,i) for s in stack[h:]))
    return tuple(visit(0,(),()))


def _contraction(ks, graph):
    d = [0]*len(ks)
    p = {(1,)*len(ks): 1}
    for i,j,a in graph:
        if not 0<=i<j<len(ks) or a<0:
            raise ValueError("expected edges (i,j,a) with 0 <= i < j and a >= 0")
        d[i] += a
        d[j] += a
        q = {}
        for v,b in p.items():
            for n in range(a+1):
                z = list(v)
                z[i] += n
                z[j] += a-n
                add(q,{tuple(z):b*(-1)**n*comb(a,n)})
        p = q
    if tuple(d)!=tuple(k-2 for k in ks):
        raise ValueError("the bracket degrees do not match the slots")
    return {s:b*prod(factorial(i-1)*factorial(k-1-i) for k,i in zip(ks,s))
            for s,b in p.items()}


def _linear(*terms):
    out = {}
    for c,A in terms:
        for ij,v in A.items():
            z = out.setdefault(ij,{})
            for s,b in v.items():
                add(z.setdefault(s,{}),b,c)
    return {ij:{s:b for s,b in v.items() if b} for ij,v in out.items() if any(v.values())}


def _multiply(A,B,limit):
    out = {}
    for (i,j),x in A.items():
        for (p,q),y in B.items():
            if j!=p or q-i>limit:
                continue
            v = out.setdefault((i,q),{})
            for u,a in x.items():
                for w,b in y.items():
                    row = v.setdefault(u+w,{})
                    for m,c in a.items():
                        for n,d in b.items():
                            key = tuple(sorted(m+n))
                            row[key] = row.get(key,0)+c*d
    return out


def _series(A,n,log):
    """log(1+A), or exp(A)-1, truncated by tensor length."""
    power = A
    out = {}
    for d in range(1,n+1):
        if not power:
            break
        c = QQ((-1)**(d-1))/d if log else QQ.one()/factorial(d)
        out = _linear((1,out),(c,power))
        if d<n:
            power = _multiply(power,A,n)
    return out


def _bracket(A,B,n):
    return _linear((1,_multiply(A,B,n)),(-1,_multiply(B,A,n)))


def _bch(X,Y,n):
    """Nonlinear part of log(exp(X)exp(Y)), including all orders up to n."""
    if n<2 or not X or not Y:
        return {}
    if n<=4:
        b = _bracket(X,Y,n)
        terms = [(QQ.one()/2,b)]
        if n>=3:
            terms.append((QQ.one()/12,_bracket(_linear((1,X),(-1,Y)),b,n)))
        if n>=4:
            terms.append((-QQ.one()/24,_bracket(Y,_bracket(X,b,n),n)))
        return _linear(*terms)
    a,b = _series(X,n,False),_series(Y,n,False)
    z = _linear((1,a),(1,b),(1,_multiply(a,b,n)))
    return _linear((1,_series(z,n,True)),(-1,X),(-1,Y))


def _act(A,ks,g):
    out = {}
    for (i,j),x in A.items():
        y = out.setdefault((i,j),{})
        for s,b in x.items():
            for t,c in act(tuple(zip(ks[i:j],s)),g):
                add(y.setdefault(t,{}),b,c)
    return out


def _initial(ks):
    """C_T - 1 in every length and C_S - 1 through length r-1."""
    T0, S0 = {}, {}
    n = len(ks)
    for i in range(n):
        for j in range(i+1,n+1):
            v = ks[i:j]
            h = T0[i,j] = {}
            if j-i<n:
                b = S0[i,j] = {}
            for ss in ix(v):
                c = QQ.one()
                for l,(k,s) in enumerate(zip(v,ss)):
                    c *= -bernoulli(k)*comb(k-2,s-1)/(2*k*sum(ss[l:]))
                h[ss] = {():c}
                if j-i==n:
                    continue
                u = tuple(zip(v,ss))
                c = QQ(coefficient(u))
                if j==i+1:
                    k,s = u[0]
                    if s%2==0:
                        c *= bernoulli(s)*bernoulli(k-s)/(2*s*(k-s))
                        b[ss] = {():c}
                        continue
                    if s!=1:
                        if s!=k-1:
                            continue
                        u = ((k,1),)
                        # P(k,k-1) = -P(k,1) in signed coordinates.
                        c = -c
                b[ss] = {(u,):c}
    return T0,S0


def _endpoint(ks):
    """Implement the logarithmic fixed-point normalization at S and U."""
    n = len(ks)
    T0,S0 = _initial(ks)
    LT = _series(T0,n,True)
    LS = _series(S0,n-1,True)
    X = _act(LT,ks,S)
    first = _bch(X,LS,n)
    LU = _linear((1,X),(1,LS),(1,first))
    z = {}
    for r in range(1,n):
        h = _bch(_act(z,ks,U),_linear((-1,z)),r)
        y = _linear((1,LU),(-1,h))
        y = {ij:v for ij,v in y.items() if ij[1]-ij[0]==r}
        z.update(_linear((-QQ(2)/3,y),(-QQ.one()/3,_act(y,ks,U))))
    second = _bch(_act(z,ks,U),_linear((-1,z)),n)
    return _linear((1,LT),(1,first),(-1,second)).get((0,n),{})


def _real(row, periods):
    result = [E.zero(),E.zero()]
    @cache
    def value(u):
        if periods is None:
            return single(*u[0]) if len(u)==1 else MEV(u)
        return element(periods(u) if callable(periods) else periods[u])
    for mon,c in row.items():
        phase = sum(s for u in mon for k,s in u)
        q = E(c*(-1)**(phase//2))
        for u in mon:
            q *= value(u)
        result[phase%2] += q
    return tuple(result)


def dual_endpoint_relations(weights, *, periods=None, graphs=None):
    """Return pairs of real and imaginary relations, each equal to zero.

    Every graph gives one pair. Supply a map from words to periods to
    substitute the values of the proper subwords *before* multiplication.
    The default evaluates single slots and preserves all other MEVs.
    """
    ks = _weights(weights)
    graphs = invariants(ks) if graphs is None else tuple(graphs)
    if not graphs:
        return ()
    p = _endpoint(ks)
    ans = []
    for graph in graphs:
        row = {}
        for s,c in _contraction(ks,graph).items():
            add(row,p.get(s,{}),c)
        ans.append(_real(row,periods))
    return tuple(ans)


def dual_endpoint(weights, invariant=0, *, periods=None):
    """One pair of real and imaginary equations for the indexed invariant."""
    ks = _weights(weights)
    graphs = invariants(ks)
    if not graphs:
        raise ValueError("these slots admit no invariant contraction")
    return dual_endpoint_relations(ks,periods=periods,graphs=(graphs[index(invariant)],))[0]
