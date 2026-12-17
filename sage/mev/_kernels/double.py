"""All-weight level-one reduction of singles and doubles over QQ.

Run with Sage's Python. No p-adic group data, estimated periods or modular
rank guesses enter the algorithm. The enclosing package provides the public interface.
A basis consists of actual Lambda values, with the empty word for 1.
Ranks are unconditional reduction ranks. Their interpretation as dimensions
of the numerical spans uses the arithmetic hypotheses of the article.
"""
from sage.all import (QQ, ZZ, PolynomialRing, bernoulli, matrix, vector,
                      identity_matrix, zero_matrix, prime_range)
from collections import Counter
from functools import cache, lru_cache
from itertools import product
from math import comb, factorial as fac

from .common import action, dims, divisors

Id=(1,0,0,1)
S=(0,-1,1,0)
U=(1,-1,1,0)
U2=(0,-1,1,-1)
ONE=("constant",)

def trans(a):
    return (1,QQ(a),0,1)
def matmul(g,h):
    a,b,c,d=g
    m,n,o,p=h
    return a*m+b*o,a*n+b*p,c*m+d*o,c*n+d*p
def scale(k,s):
    return (-1)**(s-1)*comb(k-2,s-1)

@cache
def rho(k,g):
    A=zero_matrix(QQ,k-1)
    for i in range(1,k):
        for j,x in action(k,i,g):
            A[j-1,i-1]+=x
    return A

@lru_cache(maxsize=12)
def tens(k,l,g):
    return rho(k,g).tensor_product(rho(l,g),subdivide=False)

def tensor(x,y):
    return vector(QQ,[a*b for a in x for b in y])

def plus(v,w,s=1):
    if s:
        for j,x in w.items():
            a=v.get(j,0)+s*x
            if a:v[j]=a
            elif j in v:del v[j]
    return v

def times(v,s):
    return {i:x*s for i,x in v.items() if x*s}

@cache
def c(k):return -bernoulli(k)/(2*k)
@cache
def srat(k,s):
    if s%2:return QQ.zero()
    return bernoulli(s)*bernoulli(k-s)/(2*s*(k-s))
def prodlabel(k,l):return ("product",min(k,l),max(k,l))
def single(k,s):
    if s==1:return {("single",k):QQ.one()}
    if s==k-1:return {("single",k):-QQ.one()}
    if srat(k,s):return {ONE:srat(k,s)}
    return {}
def pairprod(k,l,s,t):
    x,y=single(k,s),single(l,t)
    if not x or not y:return {}
    if ONE in x:return times(y,x[ONE])
    if ONE in y:return times(x,y[ONE])
    return {prodlabel(k,l):x[("single",k)]*y[("single",l)]}

# Rogers--Zudilin reduction, odd parity.  The modular basis in weight d
# consists of G_d and the rational triangular cusp basis
# Delta^a E4^b E6^e with e in {0,1}.  E2,E4,E6 have constant term one.
R=PolynomialRing(QQ,names=("E2","E4","E6"))
E2,E4,E6=R.gens()
Delta=(E4**3-E6**2)/1728

def D(f):
    return (f.derivative(E2)*(E2**2-E4)/12
           +f.derivative(E4)*(E2*E4-E6)/3
           +f.derivative(E6)*(E2*E6-E4**2)/2)

def exponent(d,a):
    r=(d//2)%2
    b=(d-12*a-6*r)//4
    assert b>=0 and 4*b+12*a+6*r==d
    return b,r

@cache
def basis(d,a):
    b,r=exponent(d,a)
    return Delta**a*E4**b*E6**r

@cache
def modular(d,a=0):
    if a:return basis(d,a)
    if d==2:return c(2)*E2
    n=dims(d)
    if not n:return c(d)*basis(d,0)
    T=PolynomialRing(QQ,"q")
    def four(k):
        return T([c(k)]+[sum(t**(k-1) for t in divisors(i))
                              for i in range(1,n+1)])
    x,y=four(4)/c(4),four(6)/c(6)
    delta=(x**3-y**2)/1728
    diff=four(d)
    f=R.zero()
    for a in range(n+1):
        b,r=exponent(d,a)
        z=diff[a]
        f+=z*basis(d,a)
        diff-=z*(delta**a*x**b*y**r).truncate(n+1)
    assert not diff
    return f

@cache
def deriv(d,a,b):
    if not b:return modular(d,a)
    return D(deriv(d,a,b-1))

@cache
def quasi(w):
    rows=[(w-2*b,a,b) for b in range(w//2) for a in range(dims(w-2*b)+1)]
    pol=[deriv(*x) for x in rows]
    mon=sorted({m for f in pol for m in f.monomials()})
    C=matrix(QQ,[[f.monomial_coefficient(m) for f in pol] for m in mon])
    assert C.is_square()
    return rows,mon,C.inverse()

@cache
def expand(u,v,h):
    labels,mon,inv=quasi(u+v+2*h)
    f=modular(v)*deriv(u,0,h)
    vec=inv*vector(QQ,[f.monomial_coefficient(t) for t in mon])
    out=[(*row,b) for row,b in zip(labels,vec) if b]
    assert f==sum(b*deriv(d,a,i) for d,a,i,b in out)
    return out

def zeta(n):
    assert n>=2
    if n%2:return ("single",n+1),-QQ(2)/fac(n-1)
    return ONE,-bernoulli(n)/(2*fac(n))

@cache
def mellin(n,d,j,a=0):
    if a:return {("modular",d,j,a):QQ((-1)**((n-1)//2))}
    assert j>0
    i,x=zeta(d+j)
    k,y=zeta(j+1)
    assert (i==ONE)!=(k==ONE)
    return {k if i==ONE else i:(-1)**((n+d+2*j+1)//2)*fac(d+j-1)*x*y}

@cache
def odd(k,l,s,t):
    n,w=s+t,k+l
    assert n%2 and k>=4 and l>=4
    if k>l:return plus(pairprod(k,l,s,t),odd(l,k,t,s),-1)
    if 2*n<w:return times(odd(l,k,l-t,k-s),-1)
    p=min(k,w-n)
    r,A=k-p,w-n-p
    u,v,B=1+r+A,1+n-k,n+A
    assert p>=3 and r+1<=s<k and B==u+v+p-2
    def poly(x):
        z=QQ.one()
        for j in range(r+1,k):
            if j!=s:z*=x-j
        return z
    sign=(-1)**((w-n-1)//2)
    out=pairprod(k,l,s,t) if s<k-1 else {}
    if u==2:plus(out,mellin(n,v,p-1),-sign*poly(r)/2)
    if v==2:plus(out,mellin(n,u,p-1),-sign*poly(k)/2)
    for h in range(p-1):
        b=sum((-1)**(h-i)*comb(h,i)*poly(-i-A) for i in range(h+1))/fac(h)
        if not b:continue
        for d,a,g,x in expand(u,v,h):
            j=p-2-h+g
            assert d+j==B+h-g and d+2*j==w-2
            plus(out,mellin(n,d,j,a),-sign*b*(-1)**h*x*fac(B+h-1)/fac(d+j-1))
    return out


# Real part of C' in the gauge of section 8. One word of SL2 matrices is
# represented by its product g, rational single vectors x,y, and the
# affine map M Z + v on Z = Re C'_S[k,l]. The first index varies slowly.
def edge(k,l,g,x,y,M,b):return (g,x,y,M,b)

def atS(k,l):
    def v(d):return vector(QQ,[scale(d,i)*srat(d,i) for i in range(1,d)])
    N=(k-1)*(l-1)
    return edge(k,l,S,v(k),v(l),identity_matrix(QQ,N),vector(QQ,N))

def atT(k,l,z=1):
    z=QQ(z)
    def v(d):return vector(QQ,[c(d)*comb(d-2,i-1)*z**i/i for i in range(1,d)])
    x,y=v(k),v(l)
    # The simplex on [-z,0] has coefficient with denominator (i+j)j.
    b=vector(QQ,[x[i-1]*y[j-1]*i/(i+j)
                 for i in range(1,k) for j in range(1,l)])
    return edge(k,l,trans(z),x,y,zero_matrix(QQ,len(b)),b)

def actedge(k,l,E,h):
    g,x,y,M,b=E
    A=tens(k,l,h)
    return edge(k,l,matmul(g,h),rho(k,h)*x,rho(l,h)*y,A*M,A*b)

def compose(k,l,E,F):
    h,X,Y,L,a=F
    g,x,y,M,b=actedge(k,l,E,h)
    return edge(k,l,g,x+X,y+Y,M+L,b+a+tensor(x,Y))

def word(k,l,letters,tail=Id):
    """Compose from the right, accumulating the images of each S slot.

    The unknown two-slot matrix occurs exactly once per S, and has
    coefficient zero on a translation. Transport every such coefficient
    directly by its suffix in GL_2. This avoids multiplying two dense
    matrices of order (k-1)(l-1) for every letter of a Hecke path.
    """
    N=(k-1)*(l-1)
    g=tail
    x,y=vector(QQ,k-1),vector(QQ,l-1)
    b,M=vector(QQ,N),zero_matrix(QQ,N)
    for z in reversed(letters):
        if z=="S":
            h=S
            u=vector(QQ,[scale(k,i)*srat(k,i) for i in range(1,k)])
            v=vector(QQ,[scale(l,i)*srat(l,i) for i in range(1,l)])
            M += tens(k,l,g)
        else:
            h=trans(z)
            u=vector(QQ,[c(k)*comb(k-2,i-1)*z**i/i for i in range(1,k)])
            v=vector(QQ,[c(l)*comb(l-2,i-1)*z**i/i for i in range(1,l)])
            B=matrix(QQ,k-1,l-1,[u[i-1]*v[j-1]*i/(i+j)
                       for i in range(1,k) for j in range(1,l)])
            b += vector(QQ,(rho(k,g)*B*rho(l,g).transpose()).list())
        u,v = rho(k,g)*u,rho(l,g)*v
        b += tensor(u,y)
        x,y = u+x,v+y
        g=matmul(h,g)
    return edge(k,l,g,x,y,M,b)

def decompose(g):
    # Factor modulo the central sign into integral T-powers and S.
    a,b,c0,d=g
    res=[]
    while c0:
        n=a//c0
        if n:res.append(n)
        res.append("S")
        a,b,c0,d=c0,d,n*c0-a,n*d-b
    assert a==d and a in (1,-1)
    if b:res.append(b//a)
    return res

@cache
def hecke_edges(p):
    if p==1:return [(["S"],Id)]
    data=[(["S"],(p,0,0,1)),(["S"],(1,0,0,p))]
    for a in range(1,p):
        d=pow(a,-1,p)
        b=(a*d-1)//p
        g=(d,-b,-p,a)
        # gamma infinity=a/p.  Initial tangent shift -d/p -> 0
        # in the gamma chart, terminal shift 0 -> a/p at infinity.
        ops=[QQ(d)/p]+decompose(g)+[QQ(a)/p]
        data.append((ops,(1,0,0,p)))
    return data

def hecke_data(k,l,p):
    N=(k-1)*(l-1)
    M=zero_matrix(QQ,N)
    v,t=vector(QQ,N),vector(QQ,N)
    for letters,g in hecke_edges(p):
        _,x,y,A,b=word(k,l,letters,tail=g)
        M+=A
        v+=b
        t+=tensor(x,y)
    return M,v,t

def solve(L,B):
    # L*X+B=0, free coordinates supplemented by known columns B.
    m=L.ncols()
    H=L.augment(B).echelon_form()
    P=H.pivots()
    if P and P[-1]>=m:raise ValueError(("inconsistent equation",H[len(P)-1,:]))
    free=[i for i in range(m) if i not in P]
    J=zero_matrix(QQ,m,len(free)+B.ncols())
    for a,i in enumerate(free):J[i,a]=1
    for a,i in enumerate(P):
        for j,f in enumerate(free):J[i,j]=-H[a,f]
        J[i,len(free):]=-H[a,m:]
    R=L*J
    assert R[:,:len(free)].is_zero() and R[:,len(free):]==-B
    return J,free

def swap(k,l):
    return [a*(l-1)+b for b in range(l-1) for a in range(k-1)]

def local(k,l):
    # The two torsion relations for the corrected cocycle, with
    # the polynomial tangent retained.  U = T S.
    N=(k-1)*(l-1)
    eq=[]
    for letters in (["S","S"],[1,"S"]*3):
        g,x,y,M,b=word(k,l,letters)
        assert g==tuple(-u for u in Id) and x.is_zero() and y.is_zero()
        eq.append(M.augment(b.column()))
    if k==l:
        _,x,y,M,b=atS(k,l)
        eq.append((M+M[swap(k,l),:]).augment(-tensor(x,y).column()))
    L=eq[0]
    for a in eq[1:]:L=L.stack(a)
    mask=[i for i in range(N) if i%2==0]
    P,free=solve(L[:,mask],L[:,N:])
    A=zero_matrix(QQ,N,P.ncols())
    for r,i in enumerate(mask):A[i,:]=P[r,:]
    return A,[mask[i] for i in free]

def embed(A,start,N):
    V=zero_matrix(QQ,A.nrows(),N+1)
    V[:,start:start+A.ncols()-1]=A[:,:-1]
    V[:,-1:]=A[:,-1:]
    return V

def swap_matrix(k,l,Z):
    _,x,y,_,_=atS(k,l)
    A=-Z
    A[:,-1:]+=tensor(x,y).column()
    return A[swap(k,l),:]

def scalar(k,l,s,t):
    return (s-1)*(l-1)+t-1,scale(k,s)*scale(l,t)

def even_rows(w,base,p):
    # Project each transformed polynomial cochain to the P convention.
    out={}
    rhs={}
    for k in range(4,w-3,2):
        l=w-k
        if p==1:
            A=base[k]
            t=tensor(vector(QQ,[scale(k,i)*srat(k,i) for i in range(1,k)]),
                     vector(QQ,[scale(l,i)*srat(l,i) for i in range(1,l)]))
        else:
            M,b,t=hecke_data(k,l,p)
            A=M*base[k]
            A[:,-1:]+=b.column()
        for s in range(1,k):
            for j in range(1,l):
                if (s+j)%2 or not 4<=s+j<=w-4:continue
                a,d=scalar(k,l,s,j)
                out[k,s,j]=A[a]/d
                rhs[k,s,j]=t[a]/d
    rows=[]
    for key,y in out.items():
        k,s,t=key
        alt=(s+t,t,w-k-t)
        y=y+out[alt]
        y[-1]-=rhs[key]
        if y:rows.append(y)
    return rows

# Dual moment primitives at i and exp(pi*i/3).  Store linear combinations
# of the coefficients in each two-letter slot by rows, with the affine
# constant in the last column. No triple at S enters this calculation.
@cache
def elliptic_single(k):
    s=atS(k,4)[1]
    t=atT(k,4)[1]
    x=rho(k,S)*t
    u=x+s
    z=-(2*u+rho(k,U)*u)/3
    assert rho(k,U)*z-z==u
    return (x,s,rho(k,U)*z,-z),t

def elliptic_pair(k,l,Z):
    # First two arguments and last two arguments of the two BCH brackets.
    (x,y,a,b),t=elliptic_single(k)
    (X,Y,A,B),T=elliptic_single(l)
    e=tensor(x,Y)-tensor(y,X)
    f=tensor(a,B)-tensor(b,A)
    P=zero_matrix(QQ,Z.nrows(),Z.ncols())
    P[:,-1:]=(tens(k,l,S)*(atT(k,l)[-1]-tensor(t,T)/2)).column()
    Q=Z[:,:]
    Q[:,-1:]-=tensor(y,Y).column()/2
    u=P+Q
    u[:,-1:]+=(e-f).column()/2
    M=tens(k,l,U)
    z=-(2*u+M*u)/3
    assert M*z-z==u
    return (P,Q,M*z,-z),(e,f)

def dual_cubic(k,l,h,X,Y):
    # Normalised Omega_12^(l-2) Omega_13^(h-2) has coefficient
    # (-1)^r/binomial(K,r) on exponents (r,v,z) with r+v+z=K.
    K,L,H=k-2,l-2,h-2
    assert K==L+H
    left,t=elliptic_single(k)
    _,T=elliptic_single(l)
    right,F=elliptic_single(h)
    M,e=elliptic_pair(k,l,X)
    N,f=elliptic_pair(l,h,Y)
    short=vector(QQ,Y.ncols())
    here=vector(QQ,X.ncols())
    tangent=QQ.zero()
    extra=QQ.zero()
    for v,z in product(range(L+1),range(H+1)):
        r=K-v-z
        coeff=QQ((-1)**r)/comb(K,r)
        ix=v*(h-1)+z
        iy=r*(l-1)+v
        for j,sign in enumerate((1,-1)):
            a,b=2*j,2*j+1
            # [x2,y1]/2 + [x1,y2]/2 + [x1-y1,[x1,y1]]/12.
            here+=sign*coeff*(M[a][iy]*right[b][z]-M[b][iy]*right[a][z])/2
            short+=sign*coeff*(left[a][r]*N[b][ix]-left[b][r]*N[a][ix])/2
            here[-1]+=sign*coeff*((left[a][r]-left[b][r])*f[j][ix]
                                -e[j][iy]*(right[a][z]-right[b][z]))/12
        # [log C_T]_3 and the surviving 1/2 [B,[B,C_T[1]]] term.
        i,j,d=QQ(r+1),QQ(v+1),QQ(z+1)
        tangent+=coeff*t[r]*T[v]*F[z]*(i*j/((i+j+d)*(j+d))
                                    -(j/(j+d)+i/(i+j))/2+QQ(1)/3)
        if v==L and z==H:extra+=coeff*c(k)/2
    return here,short,tangent,extra

def dimsums(w):
    return sum(dims(d) for d in range(12,w,2))

def dictionary(v,L):
    return {L[i]:x for i,x in enumerate(v) if x}

def coeff(v,labels):
    return vector(QQ,[v.get(x,0) for x in labels])

def assemble(w,known,check_primes):
    q=0
    tmp={}
    for k in range(4,w//2+1,2):
        A,free=local(k,w-k)
        tmp[k]=(A,q)
        q+=len(free)
    base={}
    for k,(A,idx) in tmp.items():
        l=w-k
        base[k]=embed(A,idx,q)
        if l!=k:base[l]=swap_matrix(k,l,base[k])
    h=(w-6)//4
    a=dimsums(w)
    target=2*h+a
    orig=even_rows(w,base,1)
    def rank(rows):
        return matrix(QQ,rows).rank() if rows else 0
    rb=q-rank(orig)
    assert rb==h+sum(comb(dims(w-2-2*i)+int(i>0 and i%2==0)+1,2)
                         for i in range((w-4)//2)),(w,rb)
    primes=[]
    for p in sorted(set(prime_range(2,(w-2)//12+1))|{2}|set(check_primes)):
        if q-rank(orig)==target and p not in check_primes:continue
        primes.append(int(p))
        orig+=even_rows(w,base,p)
    assert q-rank(orig)==target,(w,q,rb,target,q-rank(orig))
    # The comparison with all odd/even L-values is uniform in w.
    # The only cross-weight right sides come from the dual endpoint recursion.
    eq=[(x[:-1],{ONE:x[-1]}) for x in orig]
    for i in range(2,(w-4)//2,2):
        m=w-4-2*i
        k,l,h1=m+i+2,i+2,m+2
        sy,Y=known[l,h1]
        assert sy[-1]==ONE
        row,s,r,g=dual_cubic(k,l,h1,base[k],Y)
        const=plus(dictionary(s,sy),{ONE:row[-1]+r,prodlabel(l,h1):g})
        eq.append((row[:-1],const))
    names=sorted({key for x,y in eq for key in y if key!=ONE})+[ONE]
    L=matrix(QQ,[x for x,y in eq]) if eq else zero_matrix(QQ,0,q)
    B=matrix(QQ,[coeff(y,names) for x,y in eq]) if eq else zero_matrix(QQ,0,1)
    sol,free=solve(L,B)
    assert len(free)==h+a,(w,len(free),h,a)
    labels=[("parameter",w,j) for j in range(len(free))]+names
    transform=sol.stack(matrix(QQ,1,len(labels),[0]*(len(labels)-1)+[1]))
    for k,V in base.items():
        known[k,w-k]=(labels,V*transform)
    tens.cache_clear()
    return q,rb,target,len(free),primes

def even(k,l,s,t,known):
    names,Z=known[k,l]
    ix,b=scalar(k,l,s,t)
    v=dictionary(Z[ix]/b,names)
    # Undo the endpoint correction at S.
    if s==1 and t==l-1:plus(v,{prodlabel(k,l):-QQ.one()})
    if (s,t)==(1,1) or (s,t)==(k-1,l-1):plus(v,{prodlabel(k,l):QQ(1)/2})
    return v

def real(v,p):
    sign=(-1)**(p//2)
    assert all((x[0] in ("single","modular"))==bool(p%2) for x in v),v
    return times(v,sign)

def ranks(rows):
    cols=sorted({x for v in rows for x in v})
    return matrix(QQ,[coeff(v,cols) for v in rows]).rank() if rows and cols else 0

def step(w,known,check_primes=()):
    n=w//2
    trace=assemble(w,known,check_primes)
    a=dimsums(w)
    vals={}
    for k in range(4,w-3,2):
        l=w-k
        for s,t in product(range(1,k),range(1,l)):
            vals[k,l,s,t]=odd(k,l,s,t) if (s+t)%2 else even(k,l,s,t,known)
    O=[]
    for (k,l,s,t),v in vals.items():
        u=pairprod(k,l,s,t)
        assert plus(plus(u,v,-1),vals[l,k,t,s],-1)=={},("shuffle",k,l,s,t)
        assert v==times(vals[l,k,l-t,k-s],(-1)**(s+t)),("reflection",k,l,s,t)
        if (s+t)%2:O.append(v)
        elif 4<=s+t<=w-4:
            u=pairprod(k,l,s,t)
            assert plus(plus(u,v,-1),vals[s+t,w-s-t,t,l-t],-1)=={},("even",k,l,s,t)
    ro=ranks(O)
    rr=ranks(list(vals.values()))
    assert ro==n-2+a and rr==2*n-4+(n-3)//2+2*a,(w,ro,rr,a)
    return {x:real(v,sum(x[-2:])) for x,v in vals.items()},trace+(ro,rr)

def all_rows(w,check_primes=(),quiet=False):
    known={}
    out={():{ONE:QQ.one()}}
    if not quiet:
        print("W | cocycle | even exchange | Hecke | dual endpoints | primes used | odd | exact weight | rectangle",flush=True)
    for t in range(4,w+1,2):
        for s in range(1,t):
            out[t,s]=real(single(t,s),s)
        if t<8:continue
        vals,info=step(t,known,check_primes)
        out.update(vals)
        n=t//2
        m=n+comb(n-2,2)+2*sum(dimsums(v) for v in range(14,t+1,2))
        assert ranks(list(out.values()))==m
        if not quiet:print(t,"|",*info,m,flush=True)
    return out

def order(v):
    if not v:return (-1,)
    if len(v)==2:return (v[0],0,v[1])
    k,l,s,t=v
    return (k+l,1 if s==t==1 else 2 if (s+t)%2 else 3,k,l,s,t)

def reduction(values):
    """Eliminate over QQ, keeping the first available actual Lambda values."""
    echelon={}
    basis=[]
    rows={}
    for word in sorted(values,key=order):
        x=values[word].copy()
        out={}
        while x:
            u=min(x)
            d=x[u]
            if u in echelon:
                row,coordinates=echelon[u]
                plus(x,row,-d)
                plus(out,coordinates,d)
            else:
                j=len(basis)
                basis.append(word)
                ans={j:QQ.one()}
                echelon[u]=(times(x,1/d),times(plus(ans.copy(),out,-1),1/d))
                out=ans
                break
        check={}
        for j,d in out.items():plus(check,values[basis[j]],d)
        assert values[word]==check,word
        rows[word]=out
    assert len(basis)==ranks(list(values.values()))
    return basis,rows
