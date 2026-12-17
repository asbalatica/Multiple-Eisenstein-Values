"""Arithmetic and polynomial actions from the level-one verification scripts."""
from collections import Counter
from functools import cache
from math import comb, factorial, prod, gcd
from fractions import Fraction as Q

@cache
def divisors(n):
    return [i for i in range(1,n+1) if n%i==0]

@cache
def mobius(n):
    return 1 if n==1 else -sum(mobius(d) for d in divisors(n) if d<n)

@cache
def dims(k):
    return sum(1 for x in range(0,k-11,4) if (k-12-x)%6==0)

@cache
def tensor_char(w,r):
    if r==0: return {0:1} if w==0 else {}
    p = Counter()
    for k in range(4,w-4*(r-1)+1,2):
        for j,a in tensor_char(w-k,r-1).items():
            for h in range(2-k,k-1,2): p[h+j] += a
    return dict(p)

@cache
def character(w,r):
    p = Counter()
    for d in divisors(gcd(w,r)):
        for j,a in tensor_char(w//d,r//d).items():
            p[j*d] += mobius(d)*a
    assert all(v%r==0 for v in p.values())
    return Counter({k:a//r for k,a in p.items() if a})

@cache
def manin(w,r):
    """Dimension of the two Manin kernels taken together."""
    p = character(w,r)
    return sum((p[j]-p[j+2])*(1+2*dims(j+2)) for j in range(2,w+1,2))

def compositions(w,r):
    if not r:
        if w==0: yield ()
        return
    for k in range(4,w-4*(r-1)+1,2):
        for tail in compositions(w-k,r-1):
            yield (k,)+tail


@cache
def action(k,s,g):
    a,b,c,d = g
    out = Counter()
    for i in range(k-s):
        for j in range(s):
            h,r=k-1-s,s-1
            out[1+i+j] += comb(h,i)*comb(r,j)*a**(h-i)*b**i*c**(r-j)*d**j
    return [(i,c) for i,c in out.items() if c]

def scale(k,s):
    return (-1)**(s-1)*comb(k-2,s-1)

@cache
def bern(n):
    if not n: return Q(1)
    return -sum(comb(n+1,j)*bern(j) for j in range(n))/(n+1)

def c(k): return -bern(k)/(2*k)
def gamma(k): return -Q(factorial(k-2),2)
def lam(u): return prod(scale(k,s) for k,s in u)

def step(u):
    """Transpose of R_m on C coordinates (binomials included)."""
    if not u: return
    m,s=u[0]
    if s==1: yield m,gamma(m),u[1:]
    m,s=u[-1]
    if s==m-1: yield m,-gamma(m),u[:-1]
    for i in range(len(u)-1):
        (l,s),(m,t)=u[i:i+2]
        if l==m: continue
        sign=1
        if l<m: l,s,m,t,sign=m,t,l,s,-1
        h=l-m+2
        j=s+t-m+1
        if not 1<=j<h: continue
        a=m-1-t
        val=sign*gamma(m)*c(l)/c(h)*(h-1)/(l-1)*(-1)**a*comb(m-2,a)
        yield m,val,u[:i]+((h,j),)+u[i+2:]

@cache
def symC(u):
    if not u: return {():Q(1)}
    out=Counter()
    for m,v,z in step(u):
        for a,b in symC(z).items(): out[(m-1,)+a]+=v*b
    return {v:x for v,x in out.items() if x}

def symbol(u):
    assert all(k>=4 and k%2==0 and 1<=s<k for k,s in u)
    return {v:x/lam(u) for v,x in symC(u).items()}

@cache
def shuffle(u,v):
    if not u or not v: return {u+v:1}
    out=Counter()
    for a,x in shuffle(u[1:],v).items(): out[u[:1]+a]+=x
    for a,x in shuffle(u,v[1:]).items(): out[v[:1]+a]+=x
    return out

def plus(out,A,s=1):
    for u,b in A.items():
        out[u]+=s*b
        if not out[u]: del out[u]

def times(A,B):
    out=Counter()
    for u,c1 in A.items():
        for v,c2 in B.items(): plus(out,shuffle(u,v),c1*c2)

def h(p):return max(4,p+2+p%2)
