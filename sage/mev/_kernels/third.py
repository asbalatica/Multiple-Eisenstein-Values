"""Length-three calculation. Exact sparse rational arithmetic on lowest
vectors. Slots are (modular weight, exponent of Y), zero based here.
Computes with all embeddings at once when T2 has simple spectrum.
The scalar-free test is used only when verified by linear algebra.
"""
from math import comb,factorial as fact,prod
from fractions import Fraction as Q
from functools import cache
from itertools import product
from collections import Counter,defaultdict
from .common import dims, action, mobius, divisors, c, plus, h
from .common import gamma
@cache
def period_basis(m):
    import sympy as sp
    def R(g):
        B=sp.zeros(m+1,m+1)
        for s in range(1,m+2):
            for i,b in action(m+2,s,g):
                B[i-1,s-1]=b
        return B
    S,U=map(R,[(0,-1,1,0),(1,-1,1,0)])
    I=sp.eye(m+1)
    # The two homogeneous cocycle relations.
    A=(I+S).col_join(I+U+U**2)
    return sp.Matrix.hstack(*A.nullspace()).T.rref()[0]

def slot(k,b=None):
    return {((k,k-2 if b is None else b),):Q(1)}

def bracket(a,b):
    z=Counter()
    for i,x in a.items():
        for j,y in b.items():
            z[i+j]+=x*y
            z[j+i]-=x*y
    return Counter({i:x for i,x in z.items() if x})

def substitute(v,rule):
    z=Counter()
    for r,x in v.items():
        for i,a in enumerate(r):
            for block,y in rule(*a).items(): z[r[:i]+block+r[i+1:]]+=x*y
    return Counter({i:x for i,x in z.items() if x})

@cache
def incl(k,l,e,t):
    # I^e_{K,L} on X^(m-t)Y^t. K=k-2,L=l-2.
    K,L=k-2,l-2
    m=K+L-2*e
    assert 0<=e<=min(K,L) and 0<=t<=m
    r=Counter()
    for i in range(max(0,t-L+e),min(t,K-e)+1):
        q=Q(comb(K-e,i)*comb(L-e,t-i),comb(m,t))
        for j in range(e+1):
            r[((k,i+j),(l,t-i+e-j))]+=q*(-1)**j*comb(e,j)
    return {a:x for a,x in r.items() if x}

def check_lowest(r,m):
    assert all(sum(k-2-2*b for k,b in t)==-m for t in r)
    z=Counter()
    for t,x in r.items():
        for i,(k,b) in enumerate(t):
            if b<k-2:z[t[:i]+((k,b+1),)+t[i+1:]]+=x*(k-2-b)
    assert not any(z.values())

@cache
def hecke(d,parity):
    # T2 on the even/odd polynomial. Paths 1/2 -> 0 -> infinity.
    import sympy as sp

    m=d-2
    X=period_basis(m)
    vals=[r for r in X.tolist() if all(r[i]==0 for i in range(1-parity,m+1,2))]
    P=sp.Matrix(vals).T
    T=sp.zeros(m+1,m+1)
    for g,z in [((2,0,0,1),1),((1,0,0,2),1),((1,1,0,2),1),((1,1,-2,0),-1)]:
        for i in range(m+1):
            for b,x in action(d,i+1,g):
                T[b-1,i]+=x*z
    assert (P.row_join(T*P)).rank()==P.cols
    s=dims(d)
    assert P.cols==s+1-parity
    if not parity:P=(T-(1+2**(d-1))*sp.eye(m+1))*P
    C=sp.Matrix.hstack(*P.columnspace())
    assert C.cols==s
    left=C.T.rref()[1]
    D=C[left,:].inv()*(T*C)[left,:]
    assert T*C==C*D
    pol=D.charpoly().as_poly()
    if not pol.is_sqf: raise ValueError('need a separating Hecke operator')
    # A normalised eigenvector r with T r=lambda*r satisfies
    # ell T^i r=lambda^i, ell taking coefficient at parity.
    M=sp.Matrix.vstack(*(C[parity,:]*D**i for i in range(s)))
    B=C*M.inv()
    coeff=tuple(int(a) for a in reversed(pol.all_coeffs()))
    assert coeff[-1]==1
    G=sp.zeros(s)
    for i in range(s-1): G[i,i+1]=1
    for i in range(s): G[s-1,i]=-coeff[i]
    assert T*B==B*G
    return tuple(tuple(map(Q,r)) for r in B.T.tolist()),coeff

@cache
def period(d,j,index=0):
    assert hecke(d,0)[1]==hecke(d,1)[1]
    return hecke(d,j%2)[0][index]

@cache
def power(d,u):
    # lambda^u in the etale algebra Q[lambda]/charpoly(T2).
    s=dims(d)
    if u<s:return tuple(int(i==u) for i in range(s))
    t=power(d,u-1)
    pol=hecke(d,0)[1]
    return tuple((t[i-1] if i else 0)-pol[i]*t[-1] for i in range(s))

@cache
def tau(d,j,k,index=0):
    l=d+2*j+2-k
    if min(k,l)<h(j):return Q(0)
    return fact(k-2)*fact(l-2)*period(d,j,index)[k-2-j]

@cache
def P(d,j,b=None,index=0):
    r=Counter()
    w=d+2*j+2
    for k in range(h(j),w-h(j)+1,2):
        l=w-k
        plus(r,incl(k,l,j,d-2 if b is None else b),tau(d,j,k,index))
    assert all(r[a,b]==-r[b,a] for a,b in r)
    if b is None:check_lowest(r,d-2)
    return r

@cache
def insert(d,j,a,e,index=0):
    m=d-2
    M=a-2+m-2*e
    z=Counter()
    for ((_,b),(_,t)),x in incl(a,d,e,M).items():
        plus(z,bracket(slot(a,b),P(d,j,t,index)),x)
    check_lowest(z,M)
    return z

def beta(d,p,a,index=0):
    l=d+2*p+2-a
    H=l-2
    m=d-2
    e=a-2-p
    assert min(H,a-2)>=p and 0<=e<=m
    kappa=fact(p)*prod(range(m+2,m+p+2))
    nu=fact(H)//fact(H-p)*sum(Q(comb(e,t)*fact(p+t),fact(t)*comb(m,t)) for t in range(e+1))
    return Q(kappa,1)*tau(d,p,l,index)/(c(l)*nu)

def T(t,u):
    # Tate translation of weight t-1, b_1=e_t Y^(t-2)
    def rule(k,b):
        l=k+t-2
        g=c(l)/c(k)*Q(k-1,l-1)
        out=Counter()
        for ((_,a),(_,b)),x in incl(l,t,t-2,b).items():
            plus(out,bracket(slot(l,a),slot(t,b)),x*g)
        return out
    return substitute(u,rule)

def B3(a,k,l,W):
    # inner part of [D_a,[D_k,D_l]]
    def short(v):return Counter({s:x for s,x in v.items() if sum(k for k,i in s)<=W})
    p=bracket(slot(k),slot(l))
    plus(p,T(k,slot(l)))
    plus(p,T(l,slot(k)),-1)
    z=bracket(slot(a),p)
    if a+k+l+min(a,k,l)-2<=W:
        plus(z,T(a,p))
        plus(z,T(k,T(l,slot(a))),-1)
        plus(z,T(l,T(k,slot(a))))
    return short(z)


# Inner part of an ordered pair of cuspidal translations.
def aa(d,j,p,W,i=0,kp=0):
    w0=d+2*j+2
    v=d+2*p+2
    z=Counter()
    for a in range(h(p),min(W-w0,v-h(p))+1,2):
        e=a-2-p
        beta0=beta(d,p,a,kp)
        if not beta0:continue
        plus(z,insert(d,j,a,e,i),beta0)
        if not j and not e:
            for k in range(4,w0//2,2):
                l=w0-k
                plus(z,B3(a,k,l,W),-beta0*tau(d,0,k,i))
    return z

def aa_rows(d,j,p,W):
    # Both factors use the same eigenform. Multiplying in the etale
    # algebra, then taking coefficient rows, is an invertible Vandermonde
    # change of basis from the rows for all embeddings.
    result=[Counter() for _ in range(dims(d))]
    for i,k in product(range(dims(d)),repeat=2):
        z=aa(d,j,p,W,i,k)
        for out,x in zip(result,power(d,i+k)):
            if x: plus(out,z,x)
    return result

def aa_list(W):
    for d in range(12,W,2):
        if not dims(d):continue
        for j in range((W-d)//2):
            for p in range(W):
                if d+2*j+2+h(p)>W:break
                for t,z in enumerate(aa_rows(d,j,p,W)):
                    yield (d,j,p,t),z

def rank(v):
    r=Counter()
    out=[]
    for i,x in v:
        tmp=Counter(x)
        while tmp:
            u=next(iter(tmp))
            if u in r:
                plus(tmp,r[u],-tmp[u])
            else:
                q=tmp[u]
                assert q
                r[u]={t:y/q for t,y in tmp.items()}
                out.append(i)
                break
    return out

def parab(w,b):
    # b = cuspidal weight of source C_b
    X,Y,Z=[],[],[]
    for a in range(4,w-13,2):
        for d in range(12,w-a,2):
            j=(w-a-d-2)//2
            e=(a+d-2-b)//2
            if 0<=e<=min(a-2,d-2):
                for i in range(dims(d)):
                    u=insert(d,j,a,e,i)
                    lab=(a,d,j,e,i)
                    if b!=d or a%4==0:X.append((lab,u))
                    else: Y.append((lab,u))
    for q in range(3,(w-b)//2,2):
        j=(w-b-2-2*q)//2
        for i in range(dims(b)):
            x=T(q+1,P(b,j,index=i))
            check_lowest(x,b-2)
            Z.append(((q+1,b,j,i),x))
    return X,Y,Z

def parank(w,b):
    s=dims(b)
    X,Y,Z=parab(w,b)
    r=len(rank(X+Y))
    if len(rank(X+Y+Z))-r!=len(Z):
        raise ArithmeticError('scalar elimination inconclusive at '+str((w,b)))
    # For each source, omit exactly its own J for a=2 mod 4, and
    # keep exactly its own row of type T for each q. If J has full
    # rank this gives the answer without any further computation.
    assert len(Y)%s==len(Z)%s==0
    if r==len(X)+len(Y):return s*len(X)+(s-1)*len(Y)+len(Z)
    if not Y or s==1:return s*len(rank(X))+len(Z)
    # Write p(x)=det(x-T2), and let u denote the chosen source
    # eigenvalue. For each exceptional a omit f=g by taking all
    # coefficient rows of (x-u)J(x) modulo p(x), over Q[u]/p(u).
    # Multiplying by 1,u,...,u^(s-1) and expanding into Q-columns
    # computes the sum of the ranks over all sources.
    cols=[]
    def put(z,i,row,c):
        for v,x in row.items():
            if x: z[i,v]+=c*x
    for lab,row in X:
        for i in range(s):
            out=Counter()
            put(out,i,row,1)
            cols.append(((lab,i),out))
    for k in range(0,len(Y),s):
        for j,(lab,row) in enumerate(Y[k:k+s]):
            Trow=Counter()
            for l,(_,v) in enumerate(Y[k:k+s]):plus(Trow,v,power(b,l+1)[j])
            for i in range(s):
                out=Counter()
                put(out,i,Trow,1)
                for u,x in enumerate(power(b,i+1)):
                    if x:put(out,u,row,-x)
                cols.append(((lab,i),Counter({t:v for t,v in out.items() if v})))
    return len(rank(cols))+len(Z)

def terms(W):
    n=W//2
    assert n>=2
    z1=n
    cusp=2*sum(dims(d) for d in range(12,W,2) for _ in range((W-d)//2))
    products=2*sum(dims(d)*max(0,(W-d-2-2*j)//2-1)
                for d in range(12,W,2) for j in range((W-d)//2))
    return z1,cusp,comb(n-2,2),products,comb(n-3,3) if n>=3 else 0

def plus_rows(rows):
    dct=dict(rows)
    lab=sorted(set((d,min(j,p),max(j,p),i) for d,j,p,i in dct))
    for d,j,p,i in lab:
        v=Counter(dct.get((d,j,p,i),{}))
        plus(v,dct.get((d,p,j,i),{}))
        yield (d,j,p,i),v

def lyndon(n,s):
    num=sum(mobius(a)*comb(n//a-s//a,s//a) for a in divisors(s) if n>=2*s)

    assert num%s==0
    return num//s

def corner(d, j, p, t):
    """All-Y coefficients of the uncorrected B row, before taking its boundary.

    Both contraction orders must vanish. In the etale Hecke algebra t
    indexes the coefficient of the t-th power of the Hecke eigenvalue.
    """
    out = Counter()
    if j or p < 2 or p % 2:
        return out
    a = p + 2
    for i in range(dims(d)):
        for k in range(dims(d)):
            scale = power(d, i+k)[t] * beta(d, p, a, k)
            if scale:
                plus(out, insert(d, 0, a, 0, i), scale)
    assert all(all(b == k-2 for k, b in u) for u in out)
    return out


def boundary(B):
    v=Counter()
    for r,b in B.items():
        s=tuple((k,k-2-t) for k,t in r)
        v[s]+=b*(-1)**sum(k-2-t for k,t in r)
        v[r]-=b
    return {s:b for s,b in v.items() if b}

@cache
def top_cuts(word, orders):
    """One binary 1 per cut is necessary in the top-depth term."""
    if not orders:
        return int(not word)
    q = orders[0]
    ends = '0' + word + '1'
    result = 0
    for start in range(len(word)-q+1):
        stop = start + q
        part = word[start:stop]
        left, right = ends[start], ends[stop+1]
        if left == right or part.count('1') != 1:
            continue
        if left == '1':
            part = part[::-1]
        i = part.index('1')
        result += (-1)**(i+int(left))*comb(q-1, i)*top_cuts(
            word[:start]+word[stop:], orders[1:])
    return result
