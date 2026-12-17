"""Level-one dimension formulas with modular weight (not half-weight) as input."""
from collections import Counter
from functools import cache
from math import comb
from operator import index

from sage.all import ZZ, PolynomialRing

from .algebra import ComparisonRequired
from ._kernels import third
from ._kernels.common import dims, divisors, mobius

R = PolynomialRing(ZZ, names=("y", "t"))
y, t = R.gens()


def _bin(n, k):
    return comb(n, k) if n >= k >= 0 else 0


def cusp_count(w):
    """a_w, counting all rational cusp basis elements and twists at cost w."""
    return ((w//2-4)**2+6)//12 if w >= 14 and w % 2 == 0 else 0


def cumulative_cusps(w):
    n = w//2-7
    if n < 0:
        return 0
    return (2*n**3+21*n**2+66*n+(72,55,56,63,64,47)[n%6])//72


def lyndon(w, r):
    """L_r(floor(w/2)), cumulative in weight."""
    if r <= 0 or w < 4*r:
        return 0
    n = w//2
    return sum(mobius(d)*comb(n//d-r//d, r//d) for d in divisors(r))//r


@cache
def _planes(w):
    """Return K, K+, K^0 and the defect of the Z triple span."""
    rows = list(third.aa_list(w))
    k = len(third.rank(rows))
    kp = len(third.rank(third.plus_rows(rows)))
    joint = []
    for label, row in rows:
        data = {(0, u): c for u, c in row.items()}
        data.update({(1, u): c for u, c in third.corner(*label).items()})
        joint.append((label, data))
    k0 = len(third.rank(joint))
    return k, kp, k0, k0-k


@cache
def _parabolic(w):
    return 2*sum(third.parank(w, b) for b in range(12, w, 2) if dims(b))


def triple_ranks(w):
    """Rational period-polynomial ranks in Sections 18 and 19."""
    w = 2*(index(w)//2)
    k, kp, k0, delta = _planes(w)
    return {"K": k, "K_plus": kp, "K_raw": k0, "delta": delta,
            "parabolic": sum(_parabolic(v) for v in range(18, w+1, 2)),
            "mixed": 2*sum(cumulative_cusps(w-a) for a in range(4, w+1, 2))}


@cache
def _product_table(kind, w, r):
    """Coefficients by (exact weight, exact length, coradical degree)."""
    r = min(r, w//4)
    h = Counter({(0, 0, 0): 1})
    if kind != "S":
        for l in range(1, r+1):
            for v in range(4*l, w+1, 2):
                h[v, l, l] = comb(v//2-l-1, l-1)
    for u in range(4, w+1, 2):
        for length, multiplicity in ((1, int(kind == "S")),
                                     (2, (2 if kind == "P" else 1)*cusp_count(u))):
            if not multiplicity:
                continue
            for (v, l, c), b in list(h.items()):
                for power in range(1, 1+min((w-v)//u, (r-l)//length)):
                    h[v+u*power, l+length*power, c+power] += (
                        b*comb(multiplicity+power-1, power))
    return h


def _products(kind, w, r, quotient):
    out = Counter()
    for (v, l, j), m in _product_table(kind, w, r).items():
        if not quotient or (v == w and l == r):
            out[j] += m
    return out


def _triple_new(kind, w):
    """Contributions through cutoff w from length exactly three."""
    if w < 12:
        return Counter()
    top = _bin(w//2-3, 3)
    if kind == "Z":
        return Counter({2: sum(cumulative_cusps(w-a) for a in range(4, w+1, 2)),
                        3: top-_planes(w)[3]})
    if kind == "D":
        k, kp, _, _ = _planes(w)
        return Counter({2: 2*sum(cumulative_cusps(w-a) for a in range(4, w+1, 2))
                        + k-kp, 3: top})
    z = triple_ranks(w)
    return Counter({2: z["mixed"]+z["K"]+z["parabolic"], 3: top})


def _base(kind, w, r):
    if min(w, r) < 0:
        return Counter()
    n = w//2
    h = Counter({0: 1})
    if r >= 1:
        h[1] = max(n-1, 0)
    if r >= 2:
        h[1] += (1 if kind == "Z" else 2)*cumulative_cusps(w)
        h[2] = _bin(n-2, 2)
    if r >= 3:
        h.update(_triple_new(kind, w))
    return +h


def _higher(kind, w, r):
    """Cases where the full top symbol exhausts the length increment."""
    if w <= 18 and r == 4:
        return Counter({4: _bin(w//2-4, 4)})
    if kind in ("calM","D") and w == 20 and r in (4,5):
        # The upper presentation gains 15 and 1 columns over the previous
        # lengths, respectively. Both ranks are attained by all-one words.
        # See tools/check_presentation.py. Any remaining relation in the
        # lower lengths can be imposed on both sides of each inclusion.
        return Counter({r: _bin(w//2-r, r)})
    if kind == "Z" and w == 20 and r in (4, 5):
        from .bases import depth_matrix
        m = depth_matrix(w, r)
        if m.rank() == m.ncols() and _planes(w)[3] == cusp_count(w-4):
            # Proposition 19.6 bounds all lengths. Saad gives the entire new
            # top symbol, so all lower degrees are already accounted for.
            return Counter({r: _bin(w//2-r, r)})
    if kind=="Z" and w in (22,24) and r>=4:
        # Check the upper count against independent products and lifts.
        from .bases import corner_rank
        from .subspaces import known_z
        total = sum(_product_table("Z",w,r).values())-sum(corner_rank(w,i) for i in range(3,r+1))
        B = known_z(w,r,True)
        if B.dimension()!=total:
            raise ComparisonRequired(f"the upper and constructive ranks do not agree at weight {w}")
        h = Counter(B.graded_dimensions())
        h.subtract(profile(kind,w,r-1))
        return +h
    raise ComparisonRequired(f"the {kind} rectangle ({w},{r}) needs a joint comparison. "
                             "Use .bounds(), .top_dimension(), or a Comparison instance.")


def profile(kind, w, r, quotient=False):
    """Dictionary of dimensions of gr^C on a rectangle or its own quotient."""
    w, r = index(w), index(r)
    if min(w, r) < 0 or (quotient and (w % 2 or r*4 > w)):
        return {}
    w = 2*(w//2)
    r = min(r, w//4)
    if kind in ("S", "P"):
        return dict(+_products(kind, w, r, quotient))
    if kind not in ("calM", "Z", "D"):
        raise ValueError("expected calM, S, Z, P or D")
    if r >= 4:
        h = _higher(kind, w, r)
        if quotient:
            if w > 4*r:
                h.subtract(_higher(kind, w-2, r))
            return dict(+h)
        h.update(profile(kind, w, r-1))
        return dict(+h)
    h = _base(kind, w, r)
    if quotient:
        h.subtract(_base(kind, w-2, r))
        h.subtract(_base(kind, w, r-1))
        h.update(_base(kind, w-2, r-1))
    return dict(+h)


def indecomposable_profile(w, r):
    if min(w, r) < 0 or w % 2 or w < 4*r:
        return {}
    if not r:
        return {}
    h = Counter({r: lyndon(w, r)-lyndon(w-2, r)})
    if r == 2:
        h[1] = 2*cusp_count(w)
    elif r == 3:
        for v, sign in ((w, 1), (w-2, -1)):
            z = triple_ranks(v)
            h[2] += sign*(z["K"]+z["parabolic"])
    elif r > 3:
        _higher("calM", w, r)
    return dict(+h)


def raw_dimension(w, r):
    if min(w, r) < 0 or w % 2 or w < 4*r:
        return 0
    if r == 0:
        return int(w == 0)
    if r == 1:
        return 2
    if r == 2:
        return w-4+(w//2-3)//2+2*cusp_count(w)
    from .spaces import Space
    return Space("M", w, r)._linear().dimension()


def algebra_generators(w, r):
    """Number of generators in each coradical degree of the generated algebra."""
    w, r = 2*(w//2), min(r, w//4)
    if r <= 0:
        return {}
    h = {1: w//2-1+(2*cumulative_cusps(w) if r >= 2 else 0)}
    if r >= 2:
        h[2] = lyndon(w, 2)
    if r >= 3:
        z = triple_ranks(w)
        h[2] += z["parabolic"]+z["K_plus"]
        h[3] = lyndon(w, 3)
    if r >= 4:
        for l in range(4, r+1):
            _higher("calM", w, l)
            h[l] = lyndon(w, l)
    return {j:b for j,b in h.items() if b}


def raw_profile(w,r):
    """Exact-weight spans of length at most two, by coradical degree."""
    if min(w,r)<0 or w%2 or w<4*r:
        return {}
    if r==0:
        return {0:1} if w==0 else {}
    if r==1:
        return {0:1,1:1}
    if r==2:
        n = w//2
        return {0:1,1:n-2+2*cusp_count(w),2:n-3+(n-3)//2}
    from .spaces import M
    return M(w,r)._linear().graded_dimensions()


def coradical_polynomial(space):
    """Sum of the coradical ranks of the given space, marked by t."""
    T = PolynomialRing(ZZ,"t")
    return T({int(h):ZZ(d) for h,d in space.graded_dimensions().items()})


def hilbert_polynomial(kind, w, max_length=None, *, coradical=True, comparison=None,
                       cumulative=False):
    """Return the length and coradical polynomial at weight w.

    The default uses the associated quotient by the two smaller cutoffs.
    For M it counts the exact spans instead. With cumulative=True, use
    length increments inside a single weight cutoff, including the unit.
    """
    from .spaces import Space
    w = index(w)
    r = w//4 if max_length is None else min(index(max_length), w//4)
    obj = Space(kind,w,r,comparison=comparison)
    if cumulative and (obj.is_quotient or obj.name=="M"):
        raise ValueError("cumulative=True requires calM, S, Z, P or D")
    ring = R if coradical else PolynomialRing(ZZ,"y")
    if w<0 or r<0 or (w%2 and not cumulative):
        return ring.zero()
    coeffs = Counter()
    if obj.name in ("P","S") and comparison is None:
        for (u,l,h),b in _product_table(obj.name,2*(w//2),r).items():
            if cumulative or u==w:
                coeffs[(l,h) if coradical else l]+=b
        return ring(dict(coeffs))
    previous = {}
    for l in range(r+1):
        v = Space(kind, w, l, comparison=comparison)
        if not cumulative and v.name!="M":
            v = v.quotient()
        d = v.graded_dimensions() if coradical else {0:v.dimension()}
        for j in d.keys()|previous.keys():
            coeffs[(l,j) if coradical else l] += d.get(j,0)-previous.get(j,0)
        if cumulative:
            previous = d
    return ring({k:b for k,b in coeffs.items() if b})


def hilbert_polynomials(kind, w, max_length=None, *, include_odd=False, **kw):
    """Dictionary of polynomials at all weight indices up to and including w."""
    return {v:hilbert_polynomial(kind,v,max_length,**kw)
            for v in range(0,index(w)+1,1 if include_odd else 2)}


def top_polynomial(kind,w,max_length=None,*,comparison=None,cumulative=False):
    """Diagonal y^l*t^l of the weight polynomial, recorded as y^l.

    This uses the top symbols directly, without requiring all lower ranks.
    """
    from .spaces import Space
    w=index(w)
    r=w//4 if max_length is None else min(w//4,index(max_length))
    V=Space(kind,w,r,comparison=comparison)
    if cumulative and (V.is_quotient or V.name=="M"):
        raise ValueError("cumulative=True requires calM, S, Z, P or D")
    R=PolynomialRing(ZZ,"y")
    if w<0 or r<0 or (w%2 and not cumulative):
        return R.zero()
    coeffs=[]
    for l in range(r+1):
        U=Space(kind,w,l,comparison=comparison)
        if not cumulative and U.name!="M":
            U=U.quotient()
        coeffs.append(U.top_dimension())
    return R(coeffs)


def hilbert_polynomial_bounds(kind,w,max_length=None,*,comparison=None,cumulative=False):
    """Coefficientwise lower and upper polynomials at t=1."""
    from .spaces import Space
    w=index(w)
    r=w//4 if max_length is None else min(w//4,index(max_length))
    V=Space(kind,w,r,comparison=comparison)
    if cumulative and (V.is_quotient or V.name=="M"):
        raise ValueError("cumulative=True requires calM, S, Z, P or D")
    R=PolynomialRing(ZZ,"y")
    if w<0 or r<0 or (w%2 and not cumulative):
        return R.zero(),R.zero()
    lower,upper=[],[]
    a,b=0,0
    for l in range(r+1):
        U=Space(kind,w,l,comparison=comparison)
        if not cumulative and U.name!="M":
            U=U.quotient()
        lo,hi=U.bounds()
        lower.append(max(0,lo-b))
        upper.append(hi-a)
        if cumulative:
            a,b=lo,hi
    return R(lower),R(upper)


def hilbert_series(kind, w, max_length=None, *, comparison=None, coradical=True,
                   half_weight=True, cumulative=False):
    """Truncated series in z=x^2, y and optionally t, or in x itself."""
    names = (("z" if half_weight else "x"),"y")+(("t",) if coradical else ())
    A = PolynomialRing(ZZ,names=names)
    z,*others = A.gens()
    data = hilbert_polynomials(kind,w,max_length,coradical=coradical,
                               cumulative=cumulative,comparison=comparison)
    return sum((z**(v//2 if half_weight else v)*p(*others)
                for v,p in data.items()),A.zero())
