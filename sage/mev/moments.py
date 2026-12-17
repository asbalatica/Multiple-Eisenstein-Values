"""Bernoulli faces for the dual Brunault--Zudilin method at level one.

Use E_j(t) in the horizontal convention of Section 5. Thus E_j(0)=-2G_j
for even j>=2. Weight one occurs only as an auxiliary horizontal slot.
"""
from functools import cache
from math import comb, factorial
from operator import index
from typing import NamedTuple

from sage.all import QQ, PolynomialRing, bernoulli

from .linear import add

R = PolynomialRing(QQ,names=("t","h"))
t,h = R.gens()
P = PolynomialRing(R,names=("X","Y"))
X,Y = P.gens()


def _slot(pair):
    k,s = map(index,pair)
    if k<1 or s<0:
        raise ValueError("moments require k>=1 and s>=0")
    return k,s


def beta(n,u):
    """Bernoulli polynomial B_n(u)/n! in any rational algebra."""
    return sum(bernoulli(n-i)*u**i/(factorial(i)*factorial(n-i))
               for i in range(n+1))


def moment(k,s,*,at=None):
    """Coefficients of F_{k,s}, with h=tau-tau_0, indexed by E_j."""
    k,s = _slot((k,s))
    if at not in (None,0,1):
        raise ValueError("choose a free slot, or the endpoint 0 or 1")
    if at is not None and k==1:
        raise ValueError("E_1 has a pole at an endpoint")
    u = t if at is None else R(at)
    return {k+i:h**i*beta(s-i,u)/factorial(i) for i in range(s+1)
            if (at is None or (k+i)%2==0) and beta(s-i,u)}


def collision_polynomials(first,second):
    """Q(X,Y) and Q(X,Y-X) of the two adjacent moment slots."""
    k,s = _slot(first)
    l,b = _slot(second)
    q = X*Y**(k-1)*(X+Y)**(l-1)*beta(s,t+h*Y)*beta(b,t+h*(X+Y))
    return q,q(X,Y-X)


def dual_collision(first,second):
    """Collapse F_i^+ F_{i+1} - F_i F_{i+1}^+ by Borisov--Gunnells.

    A key (a,b) denotes E_a(0) E_b(t), where E_0 means 1. Coefficients
    belong to QQ[t,h]. Entries E_a(0) with a odd vanish in level one.
    """
    p,q = collision_polynomials(first,second)
    out = {}
    for (i,j),c in p.dict().items():
        i,j = int(i),int(j)
        a = i+j+2
        if a%2==0:
            add(out,{(a,0):c*(-1)**(j+1)/(j+1)})
        add(out,{(0,a):c*(QQ((-1)**(i+1))/(i+1)
                            - QQ(factorial(i)*factorial(j))/factorial(a-1))})
    for (i,j),c in (q-p).dict().items():
        if i%2:
            add(out,{(int(i)+1,int(j)+1):c})
    return out


class Face(NamedTuple):
    """Terms at a boundary or collision. The untouched slots retain their order."""
    kind: str
    before: tuple
    coefficients: dict
    after: tuple


def dual_faces(*slots):
    """Both endpoint signs followed by every adjacent collision, in order.

    At an endpoint the coefficients are indexed by E_a(0) and the slot
    disappears. At a collision the coefficients have the convention of
    dual_collision and the new slot occupies the indicated gap.
    """
    if len(slots)==1 and slots[0] and isinstance(slots[0][0],(tuple,list)):
        slots = slots[0]
    u = tuple(map(_slot,slots))
    if not u:
        return ()
    k,s = u[0]
    l,b = u[-1]
    result = [Face("right",u[:-1],moment(l+1,b,at=1),()),
              Face("left",(),{j:-v for j,v in moment(k+1,s,at=0).items()},u[1:])]
    for i in range(len(u)-1):
        result.append(Face("collision",u[:i],dual_collision(u[i],u[i+1]),u[i+2:]))
    return tuple(result)


class PairPrimitive(NamedTuple):
    constant: object
    singles: dict
    doubles: dict


def pair_primitive(k1,k2):
    """Lemma 3.2 of dualBZ.pdf for the moment V(k1,k2;1,0).

    Keys (m,j) of singles denote the j-fold primitive of G_m-c_m at
    infinity. Keys (m,l) of doubles denote the integral of G_m times
    the first primitive of G_l-c_l, from tau to the infinite tangent.
    """
    a,b = index(k1),index(k2)
    if min(a,b)<3:
        raise ValueError("Lemma 3.2 requires both weights at least three")
    def c(n):
        return -bernoulli(n)/(2*n)
    k = a+b+1
    singles,doubles = {},{}
    if k%2==0:
        singles[k,1] = QQ((-1)**a*factorial(a-1)*factorial(b-1))/factorial(k-2)
        for m in range(4,k-3,2):
            q = 2*(comb(b-1,m-2)-comb(a-1,m-2)-int(m==b+1))*c(k-m)
            if q:
                singles[m,1]=q
        return PairPrimitive(QQ.zero(),singles,doubles)
    top = 2*(QQ.one()/(a*(a+1))-QQ.one()/(b*(b+1))
             +QQ((-1)**(a+1)*factorial(a)*factorial(b-1))/factorial(k-1))
    if top:
        singles[k+1,2] = top
    for m in range(4,k-2,2):
        q = 4*(comb(b-1,m-2)-comb(a,m-2)+int(m==a+2)-int(m==b+1))*c(k+1-m)
        if q:
            singles[m,2]=q
        v = 4*(comb(a-1,m-2)-comb(b-1,m-2)+int(m==b+1))
        if v:
            doubles[m,k+1-m] = QQ(v)
    return PairPrimitive(bernoulli(a)*bernoulli(b)/(6*a*b),singles,doubles)
