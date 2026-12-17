"""Exact finite shuffle, cocycle and binary transport equations.

Adapted from the level-one verification scripts. This module is used by
tools/extend_comparison.py in a separate Sage process.
"""
from collections import Counter, defaultdict
from itertools import product, combinations
from functools import cache, lru_cache
from math import comb, factorial
from time import perf_counter
import gc
from sage.all import QQ, bernoulli, matrix, GF, PolynomialRing
from sage.modular.multiple_zeta import B_data
from .common import shuffle, action as mono
from ..algebra import E, MEV, xi, L, weight
from ..reduction import double_data, _comparison16, single, odd_value

# All scalar variables are signed. z(v)=i^(-sum(v))*xi(v),
# P(u)=i^sum(s)*Lambda(u) and the modular variable is i*L.
def initialize(variables):
    global R, zero, one, symbols, Z
    # Polynomial-valued caches are tied to a particular ring and zeta
    # section, including when two calculations use the same ring size.
    clear_transport()
    tangent.cache_clear()
    kz.cache_clear()
    R = PolynomialRing(QQ, variables, "p", order="degrevlex")
    zero, one = R.zero(), R.one()
    symbols = {}
    Z = {(): one}

def atom(k):
    if k not in symbols:
        symbols[k] = R.gen(len(symbols))
    return symbols[k]

def phase(k):
    typ, u = k
    if typ == "E":
        return sum(s for d, s in u)
    if typ == "Z":
        return -sum(u)
    return 1

def sign(n):
    assert not n % 2
    return -1 if n % 4 else 1

def from_real(u, value):
    out = zero
    for m, c in value:
        a = phase(("E", u))-sum(phase(k) for k in m)
        term = one*c*sign(a)
        for k in m:
            term *= z(*k[1]) if k[0]=="Z" else atom(k)
        out += term
    return out

def real_rows(periods):
    names = {x: k for k, x in symbols.items()}
    for u, value in sorted(periods.items()):
        out = []
        for m, c in zip(value.monomials(), value.coefficients()):
            keys = []
            for x in m.variables():
                keys.extend([names[x]]*int(m.degree(x)))
            a = sum(phase(k) for k in keys)-phase(("E",u))
            out.append((sorted(keys), str(c*sign(a))))
        yield u, out


chosen = [(k,) for k in range(3, 22, 2)] + [
    (3,5),(3,7),(3,5,3),(3,9),(5,3,2,2),(3,3,7),(3,5,5),(3,11),(5,9)]

@cache
def words(n, depth=None):
    if not n:
        return ((),)
    if depth == 0:
        return ()
    return tuple((k,)+v for k in range(1,n+1)
                 for v in words(n-k, None if depth is None else depth-1))

@cache
def bits(v):
    return ''.join('1'+'0'*(j-1) for j in v)

@cache
def index(w):
    if not w: return ()
    assert w[0] == '1'
    return tuple(1+len(t) for t in w[1:].split('1'))

@cache
def canon(v):
    if not v: return v
    assert v[-1] >= 2
    u = index(bits(v)[::-1].translate(str.maketrans('01','10')))
    return min((u,v), key=lambda a:(len(a),a))


@cache
def stuffle(u,v):
    if not u: return {v:1}
    if not v: return {u:1}
    out = Counter({(u[0],)+t:m for t,m in stuffle(u[1:],v).items()})
    for t,m in stuffle(u,v[1:]).items():
        out[(v[0],)+t] += m
    for t,m in stuffle(u[1:],v[1:]).items():
        out[(u[0]+v[0],)+t] += m
    return dict(out)

@cache
def regular(w):
    """The shuffle constant term of a binary word, duality folded."""
    if not w: return {():QQ.one()}
    if '0' not in w or '1' not in w: return {}
    if w[0] == '0': terms = shuffle('0',w[1:])
    elif w[-1] == '1': terms = shuffle(w[:-1],'1')
    else: return {canon(index(w)):QQ.one()}
    out = defaultdict(QQ)
    for t,m in terms.items():
        if t != w:
            for v,c in regular(t).items():
                out[v] -= c * m / terms[w]
    return {v:c for v,c in out.items() if c}

def evalrow(row, values):
    return sum((c*values[v] for v,c in row.items()), zero)

def minor(A,ncols):
    """Independent rows modulo an integral prime, with bounded dense storage."""
    import random
    ids = list(range(len(A)))
    block = len(ids)
    if ncols>=1400:
        random.Random(ncols).shuffle(ids)
        block = ncols+max(300,ncols//4)
    keep = []
    for i in range(0,len(ids),max(1,block)):
        rows = keep+ids[i:i+block]
        mod = matrix(GF(65521),ncols,len(rows),
                     {(j,h):v for h,k in enumerate(rows) for j,v in A[k].items() if v},
                     sparse=False)
        keep = [rows[h] for h in mod.pivots()]
        if len(keep)==ncols:
            return keep,()
    if not keep:
        return [],tuple(range(ncols))
    return keep,mod.transpose().nonpivots()


def solve(A,B,ncols,ids=None):
    """A,B rational rows, resp. polynomial constants. Select a square
    minor modulo a prime, then solve and verify over Q, including all rows.
    """
    if ids is None:
        ids = minor(A,ncols)[0]
    if len(ids) != ncols:
        raise ValueError(("insufficient rows",len(ids),ncols))
    mat = matrix(QQ, ncols, ncols, {(i,j):x for i,t in enumerate(ids)
                                    for j,x in A[t].items() if x}, sparse=False)
    basis = sorted(set(m for t in ids for m in B[t].monomials()))
    pos = {m:i for i,m in enumerate(basis)}
    rhs = matrix(QQ, ncols, len(basis), {(i,pos[m]):c for i,t in enumerate(ids)
                     for m,c in zip(B[t].monomials(), B[t].coefficients())}, sparse=False)
    sol = mat.solve_right(rhs)
    assert mat*sol == rhs
    out = [sum((c*m for c,m in zip(r,basis) if c),zero) for r in sol.rows()]
    for row,y in zip(A,B):
        assert evalrow(row,out) == y
    return out


def z(*v):
    if v == (1,): return zero
    if len(v)==1:
        n = v[0]
        if n%2: return atom(("Z", v))
        return one*(-bernoulli(n)/(2*factorial(n)))
    return Z[canon(v)]

@cache
def kz(w):
    """Coefficient of w in chronological KZ transport for dz/z, dz/(z-1)."""
    return (-1)**w.count('1') * evalrow(regular(w),Z)


@cache
def Q(w):
    return int(w=='ba')-int(w=='ab')

@cache
def P(w):
    if w.count('a') != 1: return QQ.zero()
    j, n = w.index('a'), len(w)-1
    return bernoulli(n)*(-1)**(n-j)/(factorial(j)*factorial(n-j))

@cache
def expQ(w,den):
    if len(w)%2==1: return QQ.zero()
    m = len(w)//2
    s = 1
    for j in range(0,len(w),2):
        s *= Q(w[j:j+2])
        if not s: return QQ.zero()
    return QQ(s)/(factorial(m)*den**m)

@cache
def phi(w,negative):
    # Chronological associator Phi(P,Q), or Phi(-P-Q,Q).
    if not w: return one
    out = zero
    def visit(rest,word,coef):
        nonlocal out
        if not rest:
            out += coef*kz(word)
            return
        for j in range(1,len(rest)+1):
            a = rest[:j]
            if a.count('a')>1: break
            q = Q(a)
            p = -P(a)-q if negative else P(a)
            if p: visit(rest[j:],word+'0',coef*p)
            if q: visit(rest[j:],word+'1',coef*q)
    visit(w,'',QQ.one())
    return out

def prod_coeff(w,F,G):
    return sum((F(w[:j])*G(w[j:]) for j in range(len(w)+1)),zero)

@cache
def beta_head(w):
    return prod_coeff(w,lambda u:expQ(u,-2),lambda v:(-1)**len(v)*phi(v[::-1],False))

@cache
def beta_body(w):
    return prod_coeff(w,beta_head,lambda v:QQ((-1)**len(v))/factorial(len(v))
                      if 'a' not in v else QQ.zero())

@cache
def beta(w):
    return prod_coeff(w,beta_body,lambda v:phi(v,True))

@cache
def beta_power(w,j):
    if j==1: return beta(w) if w else zero
    return sum((beta(w[:i])*beta_power(w[i:],j-1) for i in range(1,len(w)-j+2)),zero)

@cache
def psi(w):
    u = w.translate(str.maketrans("ab","ba"))
    return (-1)**w.count('b')*sum(((-1)**(j+1)*beta_power(u,j)/j
                                    for j in range(1,len(w)+1)),zero)

@cache
def side(w):
    return prod_coeff(w,lambda u:phi(u,True),lambda v:expQ(v,4))

@cache
def chi(w):
    # -e^(-Q/4) Phi(-P-Q,Q)^(-1) (P+Q) Phi(-P-Q,Q) e^(Q/4).
    total = zero
    for i in range(len(w)):
        for j in range(i+1,len(w)+1):
            mid = w[i:j]
            if mid.count('a')>1: break
            c = P(mid)+Q(mid)
            if c: total -= (-1)**i*c*side(w[:i][::-1])*side(w[j:])
    return total



@lru_cache(maxsize=100000)
def letter(t):
    k = len(t)-1
    ids = [j for j, x in enumerate(t) if x == 'b']
    c = sum((-1)**j*comb(k,j) for j in ids)
    d = sum((-1)**(j-i)*comb(k,j-i-1) for i,j in combinations(ids,2))
    return len(ids), c-d, d

@lru_cache(maxsize=200000)
def transpose(w,k,s):
    out = Counter()
    for j in range(len(w)-k):
        n, a, b = letter(w[j:j+k+1])
        if a and n == k-s: out[w[:j]+'a'+w[j+k+1:]] += a
        if b and n == k-s+1: out[w[:j]+'b'+w[j+k+1:]] += b
    return tuple((v,c) for v,c in out.items() if c)

@cache
def transport(w,seq):
    """[w]D_last ... D_first psi, excluding the factors 2/(k-2)!."""
    if not seq: return psi(w)
    if len(w)==1+sum(k for k,s in seq):
        return Rtop(w,seq)
    return sum((c*transport(v,seq[:-1]) for v,c in transpose(w,*seq[-1])),zero)

@cache
def Rtop(w,seq):
    if not seq: return -int(w=='a')
    if len(seq)==1:
        k,s = seq[0]
        n, a, b = letter(w)
        return -a if n == k-s else 0
    return sum(c*Rtop(v,seq[:-1]) for v,c in transpose(w,*seq[-1]))

@cache
def factor(seq):
    if not seq: return QQ.one()
    return factor(seq[:-1])*2/factorial(seq[-1][0]-2)

@cache
def sequences(n):
    if n==0: return ((),)
    return tuple(((k,s),)+seq for k in range(4,n+1,2)
                 for s in range(1,k) for seq in sequences(n-k))

def abwords(n,b):
    # Order by increasing binary integer, a=0, b=1.
    for places in combinations(range(n),b):
        yield ''.join('b' if j in places else 'a' for j in range(n-1,-1,-1))

@cache
def _small_group(n,b):
    """List only words of total complementary exponent b."""
    if n==0:
        return ((),) if b==0 else ()
    return tuple(((k,k-q),)+v for k in range(4,n+1,2)
                 for q in range(1,min(k-1,b)+1)
                 for v in _small_group(n-k,b-q))


@cache
def group(n,b,top):
    if b<=4:
        return [(seq,factor(seq)) for i in ((b,) if top else range(b+1))
                for seq in _small_group(n,i)]
    return [(seq,factor(seq)) for seq in sequences(n)
            if (sum(k-s for k,s in seq)==b if top else sum(k-s for k,s in seq)<=b)]

def top_row(w):
    return {seq:c*h for seq,c in group(len(w)-1,w.count('b'),True)
            if (h:=Rtop(w,seq))}

def remainder(w, periods):
    v = psi(w) - chi(w)
    for n in range(4,len(w)-1,2):
        for seq,c in group(n,w.count('b'),False):
            if sum(s for k,s in seq)>=w.count('a'): continue
            h = transport(w,seq)
            if h: v += c*h*periods[seq]
    return v


def clear_transport():
    """Release the coefficient trees of a batch of binary probes."""
    for func in (Rtop, transport, transpose, beta_head, beta_body, beta,
                 beta_power, phi, psi, side, chi):
        func.cache_clear()


S = (0,-1,1,0)
U = (1,-1,1,0)
U2 = (0,-1,1,-1)
Id = (1,0,0,1)

def pair(k,l,s,t): return ((k,s),(l,t))

def rowadd(row,col,c):
    if not c: return
    m = row.get(col,0)+c
    if m: row[col] = m
    elif col in row: del row[col]

class System:
    """Sparse row reduction over QQ on the unknown columns only."""
    def __init__(self,cols):
        self.order = {j:i for i,j in enumerate(cols)}
        self.basis = {}
        self.used = []
        self.extra = []
        self.seen = 0

    def reduce(self,row,c=None):
        if c is None: c=zero
        v = dict(row)
        rest = {}
        while v:
            j = min(v,key=self.order.get)
            q = v.pop(j)
            if j in self.basis:
                u,a = self.basis[j]
                c -= q*a
                for k,x in u.items(): rowadd(v,k,-q*x)
            else: rest[j]=q
        return rest,c

    def add(self,row,c=None,strict=True):
        if c is None: c=zero
        self.seen += 1
        v,d = self.reduce(row,c)
        if not v:
            if d:
                if strict: raise ArithmeticError(("nonzero consistency equation",row,d))
                self.extra.append(d)
            return False
        j = min(v,key=self.order.get)
        q = QQ.one()/v.pop(j)
        self.basis[j] = ({k:c*q for k,c in v.items()},q*d)
        self.used.append((row,c))
        return True

    def solution(self,free):
        out = dict(free)
        for j in sorted(self.basis,key=self.order.get,reverse=True):
            row,c = self.basis[j]
            out[j] = -c-sum((v*out[k] for k,v in row.items()),zero)
        for row,c in self.used:
            assert c + sum((v*out[k] for k,v in row.items()),zero)==0
        return out

    def __len__(self): return len(self.basis)
    def free(self): return [j for j in self.order if j not in self.basis]


@cache
def act(seq,g):
    if not seq: return [((),1)]
    k,s = seq[0]
    return [((r,)+t,c*d) for r,c in mono(k,s,g) for t,d in act(seq[1:],g)]

def action(v,ks,g):
    out = defaultdict(lambda:zero)
    for s,c in v.items():
        if c:
            for r,h in act(tuple(zip(ks,s)),g): out[r] += c*h
    return {s:c for s,c in out.items() if c}

def tensor(*factors):
    out = {():one}
    for f in factors:
        out = {s+t:c*d for s,c in out.items() for t,d in f.items() if c and d}
    return out

def addto(out,f,scale=1):
    for s,c in f.items():
        if c: rowadd(out,s,c*scale)
    return out

def ix(ks):
    return product(*(range(1,k) for k in ks))

@cache
def coefficient(seq):
    c = 1
    for k,s in seq: c *= (-1)**(s-1)*comb(k-2,s-1)
    return c

@cache
def tangent(ks):
    out = {}
    for ss in ix(ks):
        c = QQ.one()
        for j,(k,s) in enumerate(zip(ks,ss)):
            c *= -bernoulli(k)*comb(k-2,s-1)/(2*k*sum(ss[j:]))
        out[ss]=R(c)
    return out

def primitive_data(val):
    @cache
    def get(ks,g,omit=False):
        if not ks: return {():one}
        if g=='S':
            if omit: return {}
            return {ss:coefficient(tuple(zip(ks,ss)))*val[tuple(zip(ks,ss))] for ss in ix(ks)}
        if g=='T': return tangent(ks)
        if g=='U':
            out={}
            for j in range(int(omit),len(ks)+1):
                addto(out,tensor(action(get(ks[:j],'T'),ks[:j],S),get(ks[j:],'S')))
            return out
        raise KeyError(g)
    return get

def path_rows(w,seqs,known):
    # Shuffle, S reflection, then the order-three cocycle relation.
    for word in seqs:
        for j in range(1,len(word)):
            u,v = word[:j],word[j:]
            if u<=v: yield shuffle(u,v),-known[u]*known[v]
    for word in seqs:
        rev = tuple((k,k-s) for k,s in word[::-1])
        if word<=rev:
            row = {word:QQ.one()}
            rowadd(row,rev,-(-1)**sum(s for k,s in word))
            yield row,zero
    get=primitive_data(known)
    for ks in sorted({tuple(k for k,s in seq) for seq in seqs}):
        n=len(ks)
        c={}
        # U=TS.  C_U=(C_T|S) C_S.  In (C_U|U^2)(C_U|U) C_U = 1
        # keep the full-length tangent but omit the current unknown.
        for j in range(n+1):
            for h in range(j,n+1):
                a,b,d=ks[:j],ks[j:h],ks[h:]
                addto(c,tensor(action(get(a,'U',len(a)==n),a,U2),
                               action(get(b,'U',len(b)==n),b,U),
                               get(d,'U',len(d)==n)))
        rows=defaultdict(dict)
        for ss in ix(ks):
            seq=tuple(zip(ks,ss))
            for g in (Id,U,U2):
                for tt,m in act(seq,g):
                    rowadd(rows[tt],seq,m*coefficient(seq))
        for tt in ix(ks):yield rows[tt],c.get(tt,zero)

def prepare(W, verbose=True, max_depth=None, checkpoint=None):
    nmax = W-1
    for n in range(2,nmax+1):
        if (n,) in Z: continue
        d = n if n<=12 else min(W-n,max_depth or W-n)
        var = sorted({canon(v) for v in words(n,d) if v[-1]>=2})
        ix = {v:i for i,v in enumerate(var)}
        A,B = [],[]
        def put(row, b):
            A.append({ix[v]:x for v,x in row.items() if x})
            B.append(b)
        put({(n,):1},z(n))
        preferred = B_data[n] if 13 <= n < len(B_data) else chosen
        if n==18:preferred = [(14,4),(16,2)]
        for v in preferred:
            v = tuple(map(int,v))
            if len(v)>1 and sum(v)==n and canon(v) in ix:
                put({canon(v):1},atom(("Z", v)))
        for m in range(1,n//2+1):
            for u in words(m,d-1):
                if u[-1]==1 and m>1: continue
                for v in words(n-m,d-len(u)):
                    if v[-1]==1 or (2*m==n and u>v): continue
                    b = z(*u)*z(*v)
                    row = defaultdict(QQ)
                    for t,c in stuffle(u,v).items():
                        for a,h in regular(bits(t)).items(): row[a] += h*c
                    put(row,b)
                    if m>1:
                        row = Counter()
                        for t,c in shuffle(bits(u),bits(v)).items():
                            row[canon(index(t))] += c
                        put(row,b)
        if verbose: print("MZV",n, "depth <=",d,"equations",len(A),"columns",len(var),flush=True)
        ids = None
        if n>12:
            ids,extra = minor(A,len(var))
            for j in extra:
                print("    extra multizeta generator",var[j],flush=True)
                ids.append(len(A))
                put({var[j]:1},atom(("Z", var[j])))
        sol = solve(A,B,len(var),ids)
        Z.update(zip(var,sol))
        if checkpoint:
            checkpoint(n)
    return Z


def higher(w, known, probes, *, verbose=True, extra=None, partial=False,
           constant=None, batch_size=12):
    """Impose exact double rows first, retaining the unspecified even columns."""
    now = perf_counter()
    for s in range(1,w):
        u = ((w,s),)
        known[u] = from_real(u, single(w,s))
    seqs = sorted(u for u in sequences(w) if len(u)>1)
    # Put higher lengths first so that whenever possible free variables
    # are chosen among the independent real doubles.
    sys = System(sorted(seqs, key=lambda u: (-len(u), u)))
    bases, doubles = double_data(w)
    for u in seqs:
        if len(u) != 2: continue
        if phase(("E",u)) % 2:
            sys.add({u:1},-from_real(u,odd_value(u)))
            continue
        row = {u: QQ.one()}
        rhs = zero
        for i, c in doubles[u].items():
            v = bases[i]
            a = -c*sign(phase(("E",u))-phase(("E",v)))
            if weight(v)==w:
                rowadd(row,v,a)
            else:
                rhs += a*known[v]
        sys.add(row,rhs)
    def log(*v):
        if verbose: print(*v,round(perf_counter()-now,1),"s",flush=True)
    log("doubles",w,len(sys))
    for row,c in path_rows(w,seqs,known):
        sys.add(row,c)
    act.cache_clear()
    gc.collect()
    log("path",w,len(seqs),len(sys),"remaining",len(sys.free()))
    used = 0
    if constant is None:
        constant = remainder
    for index,v in enumerate(probes):
        if batch_size and index and not index%batch_size:
            clear_transport()
        row = top_row(v)
        b = v.count("b")
        u = ((w,w-b),)
        c = row.pop(u,0)*known[u]
        if not row:
            continue
        if not sys.reduce(row)[0]:
            if extra is not None:
                residual = sys.reduce(row,c+constant(v,known))[1]
                if residual:
                    extra.append(residual)
                    log("cross-weight relation",str(residual)[:150])
            continue
        c += constant(v,known)
        assert sys.add(row,c)
        used += 1
        if used%10 == 0:log("binary",used,"remaining",len(sys.free()))
        if not sys.free():break
    clear_transport()
    free = sys.free()
    log("free",len(free),free[:15])
    if partial: return free
    sol = sys.solution({u:atom(("E",u)) for u in free})
    for row,c in path_rows(w,seqs,known):
        assert not c+sum((a*sol[u] for u,a in row.items()),zero)
    known.update(sol)
    log("verified",w)
    return free
