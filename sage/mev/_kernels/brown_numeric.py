"""Adapted from MEV/mev.py with the same integration and precision conventions.

Numerical Brown-regularized multiple Eisenstein Mellin values.

Convention:
    G_k(q) = -B_k/(2*k) + sum_{m>=1} sigma_{k-1}(m) q**m,
    Lambda(ks; ss) = Reg integral_{0<t1<...<tn<infinity}
                    product G_{kj}(i*tj) tj**(sj-1) dtj.
Here k is even and >= 2, and 1 <= s < k. At k=2 the series is the
almost holomorphic G2*(it) = -1/24 + 1/(8*pi*t) + sum sigma_1(m) q**m.
Its logarithmic regularization uses the real log(t), with log(1)=0.
No factorials or powers of
2*pi*i are included. The integral in tau coordinates instead is
i**sum(ss) times this value (holomorphic=True).

Algorithm: split at t=1 (or another positive split) and invert the lower
part using modularity. For weights >=4, compute upper tails as polynomial
q-series through total Fourier index N, integrating the zero mode as
-integral_0^t to implement Brown's tangential regularization.

Accuracy: dps requests absolute error about 10**(-dps). A conservative
analytic Fourier-tail majorant selects N. Roundoff is checked by a
second computation with 20 extra decimal digits. This is not interval
arithmetic certification. Use strings for nonintegral split points.
Words containing weight 2 truncate each input form at Fourier index N
and use a Taylor ODE backend, with analytic bounds
for Fourier and finite-endpoint truncation; Taylor convergence is checked
by increasing precision/order and reducing the step size together.

Reference for regularization and path composition:
Brunault--Zudilin, arXiv:2303.15554, Sections 2.2--2.4 (following Brown).
The polynomial recurrence and the majorant below are derived directly
from the regularized differential equation.

Requires mpmath. Example:
    from mev import multiple_eisenstein_value
    from mpmath import mp
    x = multiple_eisenstein_value([4, 6, 8], [1, 3, 5], dps=60)
    print(mp.nstr(x, 50))

CLI:
    python mev.py --weights 4 6 8 --critical 1 3 5 --dps 60
"""

from dataclasses import dataclass
from functools import lru_cache
from operator import index
from concurrent.futures import ProcessPoolExecutor
from contextlib import nullcontext
import multiprocessing
import os

from mpmath import mp
from mpmath.libmp import MPZ
from .mev_ah import AlmostHolomorphicEngine


@lru_cache(maxsize=128)
def _divisor_sums(k, cutoff):
    """Exact coefficients, reusable across precision levels and batch jobs."""
    a = [0] * (cutoff + 1)
    for d in range(1, cutoff + 1):
        power = d ** (k - 1)
        for m in range(d, cutoff + 1, d):
            a[m] += power
    return tuple(a)


@dataclass(frozen=True)
class MEVResult:
    value: object
    fourier_cutoff: int
    working_dps: int
    truncation_bound: object
    precision_delta: object
    integration_endpoint: object = None


def _make_engine(dps, cutoff, word, endpoint=None, refinement=0):
    if any(k == 2 for k, _ in word):
        return AlmostHolomorphicEngine(dps, cutoff, _divisor_sums,
                                       endpoint=endpoint, step_divisor=8+2*refinement)
    return _Engine(dps, cutoff)


class _Engine:
    """A fresh private arithmetic context and caches for one precision."""

    def __init__(self, dps, cutoff):
        self.ctx = mp.clone()
        self.ctx.dps = dps
        self.cutoff = cutoff
        self._series_cache = {}
        self._fourier_cache = {}
        self._majorant_cache = {}
        self._half_bound_cache = {}
        self._half_cache = {}
        self._inverse_rates = None

    def fourier(self, k):
        if k not in self._fourier_cache:
            a = list(_divisor_sums(k, self.cutoff))
            a[0] = -self.ctx.bernoulli(k) / (2 * k)
            self._fourier_cache[k] = a
        return self._fourier_cache[k]

    def series(self, word):
        """Lists P[m][d] represent sum_m exp(-2*pi*m*t) P_m(t)."""
        if word in self._series_cache:
            return self._series_cache[word]
        c, N = self.ctx, self.cutoff
        if not word:
            result = [[c.one]] + [[c.zero] for _ in range(N)]
        else:
            k, s = word[0]
            tail = self.series(word[1:])
            a = [c.mpf(x) for x in self.fourier(k)]
            # The zero mode is a single monomial at every depth.
            S = sum(b for _, b in word)
            P0 = [c.zero] * (S + 1)
            P0[S] = -a[0] * tail[0][-1] / S
            result = [P0]
            if self._inverse_rates is None:
                rate = 2 * c.pi
                self._inverse_rates = [c.zero] + [1/(rate*m) for m in range(1, N+1)]
            # Store coefficients by polynomial degree, with leading zero
            # Fourier modes omitted. fdot accumulates products before rounding.
            columns = []
            for d in range(len(tail[0])):
                column = [P[d] if d < len(P) else c.zero for P in tail]
                start = next((j for j, x in enumerate(column) if x), N+1)
                if start <= N:
                    columns.append((d+s-1, start, column[start:]))
            # At depth one every column is supported only at Fourier mode 0.
            if len(word) == 1:
                columns = None
            for m in range(1, N + 1):
                R = [c.zero] * S
                if columns is None:
                    R[s-1] = a[m]
                else:
                    for d, start, column in columns:
                        if start <= m:
                            count = m-start+1
                            R[d] = c.fdot(a[:count][::-1], column[:count])
                # Solve (2*pi*m) P - P' = R, descending in degree.
                inverse_rate = self._inverse_rates[m]
                P = [c.zero] * S
                above = c.zero
                for d in range(S-1, -1, -1):
                    P[d] = (R[d] + (d+1)*above) * inverse_rate
                    above = P[d]
                result.append(P)
        self._series_cache[word] = result
        return result

    def half(self, word, t):
        c = self.ctx
        if not word:
            return c.one
        key = (word, t)
        if key in self._half_cache:
            return self._half_cache[key]
        q = c.exp(-2 * c.pi * t)
        polynomials = self.series(word)
        # At the standard split t=1 polynomial evaluation is just summation.
        coefficients = ([c.fsum(P) for P in polynomials] if t == 1 else
                        [_evaluate_polynomial(c,P,t) for P in polynomials])
        result = _evaluate_polynomial(c,coefficients,q)
        self._half_cache[key] = result
        return result

    def prepare(self, word, t):
        self.series(word)

    def coefficient_majorant(self, word):
        """Return C,K,S with ||P_m||_1 <= C*(m+1)**K and deg P_m<=S.

        |a_r| <= A_k*(r+1)**(k-1), A_k=max(|a_0|,zeta(k-1)).
        A convolution introduces at most m+1 summands. Integration of
        a zero mode has coefficient norm <=1. For m>=1, integration of
        a polynomial of degree D has operator norm at most
            sum_{j=0}^D D!/(D-j)!/(2*pi)**(j+1).
        These observations give the recursive bound used here.
        """
        if word in self._majorant_cache:
            return self._majorant_cache[word]
        c = self.ctx
        if not word:
            result = (c.one, 0, 0)
        else:
            k, s = word[0]
            C, K, S = self.coefficient_majorant(word[1:])
            D = S + s - 1
            rate = 2 * c.pi
            term = 1 / rate
            terms = [term]
            for j in range(1, D + 1):
                term *= (D-j+1) / rate
                terms.append(term)
            integral_norm = max(c.one, c.fsum(terms))
            A = max(abs(c.bernoulli(k) / (2*k)), c.zeta(k-1))
            result = (C * A * integral_norm, K+k, S+s)
        self._majorant_cache[word] = result
        return result

    def half_bounds(self, word, t, cutoff):
        """Upper bounds for the whole half integral and its Fourier tail."""
        c = self.ctx
        if not word:
            return c.one, c.zero
        key = (word, t)
        if key not in self._half_bound_cache:
            C, K, S = self.coefficient_majorant(word)
            prefactor = C * max(c.one, t)**S
            q = c.exp(-2 * c.pi * t)
            # sum_{m>=0} (m+1)**K q**m = Li_{-K}(q)/q.
            total = prefactor * c.polylog(-K, q) / q
            self._half_bound_cache[key] = prefactor, q, total, K
        prefactor, q, total, K = self._half_bound_cache[key]
        # For m>=N+1, successive majorant terms have ratio <=rho.
        rho = q * (c.mpf(cutoff+3) / (cutoff+2))**K
        tail = (prefactor * (cutoff+2)**K * q**(cutoff+1) / (1-rho)
                if rho < 1 else c.inf)
        return total, tail


def _evaluate_polynomial(c, coefficients, x):
    """Horner evaluation for ascending powers in all mpmath versions."""
    z = c.zero
    for a in reversed(coefficients):
        z = a+x*z
    return z


def _split_words(word):
    for j in range(len(word) + 1):
        prefix, suffix = word[:j], word[j:]
        dual = tuple((k, k-s) for k, s in reversed(prefix))
        sign = (-1) ** sum(k//2 for k, _ in prefix)
        yield sign, dual, suffix


def _scale(ctx, word, normalization):
    if normalization == "hecke":
        return ctx.one
    return ctx.fprod(-2*k / ctx.bernoulli(k) for k, _ in word)


def _value(engine, word, split, normalization):
    c = engine.ctx
    t = c.mpf(split)
    engine.prepare(word, t)
    engine.prepare(tuple((k, k-s) for k, s in reversed(word)), 1/t)
    return _scale(c, word, normalization) * c.fsum(
        sign * engine.half(left, 1/t) * engine.half(right, t)
        for sign, left, right in _split_words(word)
    )


def _truncation_bound(engine, word, split, normalization, cutoff):
    c = engine.ctx
    t = c.mpf(split)
    bounds = []
    for _, left, right in _split_words(word):
        Bleft, Eleft = engine.half_bounds(left, 1/t, cutoff)
        Bright, Eright = engine.half_bounds(right, t, cutoff)
        error = Bleft * Eright + Bright * Eleft
        if isinstance(engine, AlmostHolomorphicEngine) and Eleft and Eright:
            # Empty halves have zero error; avoid 0*inf while bracketing N.
            error += Eleft * Eright
        bounds.append(error)
    return abs(_scale(c, word, normalization)) * c.fsum(bounds)


def _worker_count(workers, tasks):
    if workers is None:
        available = getattr(os, "process_cpu_count", os.cpu_count)() or 1
        return max(1, min(8, available, tasks))
    workers = index(workers)
    if workers < 1:
        raise ValueError("workers must be a positive integer or None")
    return min(workers, max(1, tasks), 61 if os.name == "nt" else workers)


def _new_pool(workers):
    # Explicit spawn is portable and does not inherit numerical contexts.
    return ProcessPoolExecutor(max_workers=workers,
                               mp_context=multiprocessing.get_context("spawn"))


def _pack_real(value):
    """Lossless process transport, avoiding cloned mpmath classes in pickle."""
    return tuple(int(part) for part in value._mpf_)


def _real_tuple(parts):
    # make_mpf/make_mpc take raw mantissas without converting them. With
    # Sage's gmpy2 backend libmp requires mpz even for a zero mantissa.
    sign, mantissa, exponent, count = parts
    return sign, MPZ(mantissa), exponent, count


def _pack_split(split):
    return _pack_real(split) if hasattr(split, "_mpf_") else split


def _branch_job(job):
    word, split, inverse, dps, cutoff, endpoint, refinement = job
    engine = _make_engine(dps, cutoff, word, endpoint, refinement)
    t = engine.ctx.mpf(split)
    if inverse:
        t = 1/t
    # Every suffix shares the same recursive series cache within this job.
    engine.prepare(word, t)
    return [_pack_real(engine.half(word[j:], t)) for j in range(len(word)+1)]


def _parallel_values(executor, word, split, normalization, precisions, cutoff,
                     endpoint=None, refinements=None):
    dual = tuple((k, k-s) for k, s in reversed(word))
    futures = []
    if refinements is None:
        refinements = (0,)*len(precisions)
    for dps, refinement in zip(precisions, refinements):
        futures.append((
            executor.submit(_branch_job, (dual, _pack_split(split), True, dps, cutoff,
                                         _pack_split(endpoint), refinement)),
            executor.submit(_branch_job, (word, _pack_split(split), False, dps, cutoff,
                                         _pack_split(endpoint), refinement)),
        ))
    values = []
    for dps, (left_future, right_future) in zip(precisions, futures):
        engine = _make_engine(dps, 0, word, endpoint)
        c = engine.ctx
        left = [c.make_mpf(_real_tuple(x)) for x in left_future.result()]
        right = [c.make_mpf(_real_tuple(x)) for x in right_future.result()]
        terms = [sign * left[len(word)-j] * right[j]
                 for j, (sign, _, _) in enumerate(_split_words(word))]
        values.append((engine, _scale(c, word, normalization)*c.fsum(terms)))
    return values


def _validate(ks, ss, dps, normalization, split):
    ks, ss = tuple(index(k) for k in ks), tuple(index(s) for s in ss)
    dps = index(dps)
    if len(ks) != len(ss):
        raise ValueError("ks and ss must have equal lengths")
    if any(k < 2 or k % 2 for k in ks):
        raise ValueError("Eisenstein weights must be even and >=2 (weight 2 is almost holomorphic)")
    if any(not 1 <= s < k for k, s in zip(ks, ss)):
        raise ValueError("critical indices must satisfy 1 <= s < k")
    if dps < 1:
        raise ValueError("dps must be positive")
    if normalization not in ("hecke", "constant"):
        raise ValueError("normalization must be 'hecke' or 'constant'")
    c = mp.clone()
    c.dps = dps+25
    t = c.mpf(split)
    if not c.isfinite(t) or t <= 0:
        raise ValueError("split must be finite and positive")
    return tuple(zip(ks, ss)), dps


def multiple_eisenstein_value(ks, ss, dps=50, *, normalization="hecke",
                             holomorphic=False, split=1, full_output=False,
                             workers=1, executor=None):
    """Compute the value defined in the module docstring, at any depth.

    dps is a positive integer targeting absolute error 10**(-dps).
    normalization='hecke': G_k=-B_k/(2k)+sum sigma_{k-1}(m)q^m.
    normalization='constant': E_k=G_k/(-B_k/(2k)), with constant term 1.
    At k=2 these mean G2*=G2+1/(8*pi*Im(tau)) and
    E2*=1-3/(pi*Im(tau))-24*sum sigma_1(m)q**m, respectively.
    Only s=1 is allowed at k=2. Logarithmic finite parts use log(1)=0.
    holomorphic=True multiplies by i**sum(ss), for tau-coordinate forms.
    split is positive, normally 1; changing it is an independent check.
    full_output=True returns MEVResult with numerical diagnostics.
    For weight-two words, integration_endpoint reports the finite endpoint;
    truncation_bound includes both Fourier and endpoint errors, and the
    precision comparison also increases Taylor order and reduces step size.
    workers=1 runs serially. workers=2 or 4 uses independent processes for
    the two integration branches and two precision checks. workers=None
    chooses up to four processes. An existing ProcessPoolExecutor can be
    supplied as executor to amortize process startup; it remains open.
    Put process-using calls under if __name__ == '__main__' in scripts.

    Fourier truncation is controlled by an analytic majorant evaluated
    in arbitrary precision; roundoff is checked numerically, not certified.
    The caller's global mpmath precision is left unchanged.
    """
    word, dps = _validate(ks, ss, dps, normalization, split)
    workers = _worker_count(workers, 4)
    working = dps + 25
    planning = _make_engine(working, 0, word)
    c = planning.ctx
    t = c.mpf(split)
    tolerance = c.power(10, -dps-5)
    almost_holomorphic = isinstance(planning, AlmostHolomorphicEngine)
    cutoff_tolerance = tolerance/2 if almost_holomorphic else tolerance
    cutoff = max(8, int(c.ceil((dps+10) * c.log(10) /
                              (2*c.pi*min(t, 1/t)))))
    bound = _truncation_bound(planning, word, split, normalization, cutoff)
    insufficient = 0
    while bound > cutoff_tolerance:
        insufficient = cutoff
        cutoff += max(8, cutoff//5)
        bound = _truncation_bound(planning, word, split, normalization, cutoff)
    # Find the smallest safe cutoff instead of retaining up to 20% excess.
    while cutoff-insufficient > 1:
        middle = (cutoff+insufficient)//2
        if _truncation_bound(planning, word, split, normalization, middle) <= cutoff_tolerance:
            cutoff = middle
        else:
            insufficient = middle

    endpoint = None
    if almost_holomorphic:
        endpoint = max(t, 1/t, c.mpf(2), (dps+15)*c.log(10)/(2*c.pi))
        planning.endpoint = endpoint
        while _truncation_bound(planning, word, split, normalization, cutoff) > tolerance:
            endpoint += max(c.mpf(2), endpoint/10)
            planning.endpoint = endpoint

    manager = (nullcontext(executor) if executor is not None else
               _new_pool(workers) if workers > 1 and word else nullcontext(None))
    with manager as pool:
        if pool is None:
            lower = _make_engine(working, cutoff, word, endpoint, 0)
            value = _value(lower, word, split, normalization)
            higher = _make_engine(working+20, cutoff, word, endpoint, 1)
            refined = _value(higher, word, split, normalization)
        else:
            (_, value), (higher, refined) = _parallel_values(
                pool, word, split, normalization, (working, working+20), cutoff,
                endpoint, (0, 1))
        for attempt in range(8):
            delta = abs(refined - value)
            if delta < tolerance:
                value = refined
                if holomorphic:
                    value *= higher.ctx.j ** sum(s for _, s in word)
                bound = _truncation_bound(higher, word, split, normalization, cutoff)
                result = MEVResult(value, cutoff, working+20, bound, delta, endpoint)
                return result if full_output else value
            if attempt == 7:
                break
            value = refined
            working += 20
            if pool is None:
                higher = _make_engine(working+20, cutoff, word, endpoint, attempt+2)
                refined = _value(higher, word, split, normalization)
            else:
                (higher, refined), = _parallel_values(
                    pool, word, split, normalization, (working+20,), cutoff,
                    endpoint, (attempt+2,))
    raise ArithmeticError("numerical precision did not stabilize; try increasing dps")


def _pack_result(result):
    value = result.value
    number = ((_pack_real(value.real), _pack_real(value.imag))
              if hasattr(value, "_mpc_") else (_pack_real(value), None))
    return (number, result.fourier_cutoff, result.working_dps,
            _pack_real(result.truncation_bound), _pack_real(result.precision_delta),
            _pack_split(result.integration_endpoint))


def _unpack_result(payload):
    number, cutoff, dps, bound, delta, endpoint = payload
    c = mp.clone()
    c.dps = dps
    def real(parts):
        return c.make_mpf(_real_tuple(parts))
    value = (real(number[0]) if number[1] is None else
             c.make_mpc(tuple(map(_real_tuple, number))))
    endpoint = real(endpoint) if endpoint is not None else None
    return MEVResult(value, cutoff, dps, real(bound), real(delta), endpoint)


def _batch_job(job):
    word, dps, normalization, holomorphic, split = job
    result = multiple_eisenstein_value(
        [k for k, _ in word], [s for _, s in word], dps,
        normalization=normalization, holomorphic=holomorphic,
        split=split, full_output=True, workers=1)
    return _pack_result(result)


def multiple_eisenstein_values(requests, dps=50, *, normalization="hecke",
                              holomorphic=False, split=1, full_output=False,
                              workers=None, executor=None):
    """Compute a batch of (ks, ss) requests, preserving their input order.

    All requests share the accuracy and normalization options. Duplicate
    requests are computed once. workers=None uses up to eight processes,
    bounded by available CPUs and unique jobs; workers=1 is serial.
    Batch workers always evaluate each value serially (no nested pools).
    An optional existing ProcessPoolExecutor is reused and left open.
    Process-using calls in scripts need an if __name__ == '__main__' guard.
    """
    # Validate all requests before starting work or launching processes.
    _validate((), (), dps, normalization, split)
    words = [_validate(ks, ss, dps, normalization, split)[0] for ks, ss in requests]
    unique = list(dict.fromkeys(words))
    workers = _worker_count(workers, len(unique))
    if not words:
        return []
    jobs = [(w, index(dps), normalization, holomorphic, _pack_split(split)) for w in unique]
    manager = (nullcontext(executor) if executor is not None else
               _new_pool(workers) if workers > 1 else nullcontext(None))
    with manager as pool:
        payloads = (map(_batch_job, jobs) if pool is None else
                    pool.map(_batch_job, jobs, chunksize=1))
        # Receive immutable exact tuples. Rebuild each returned number in its
        # own context, including duplicate requests, so contexts do not alias.
        results = dict(zip(unique, payloads))
    output = [_unpack_result(results[word]) for word in words]
    return output if full_output else [result.value for result in output]
