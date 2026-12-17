"""Almost holomorphic weight-two backend for mev.py.

G2*(it) = -1/24 + 1/(8*pi*t) + sum sigma_1(m) exp(-2*pi*m*t).
Regularization discards the constant term in t and log(t) at infinity,
with real log(1)=0. Zero modes are integrated symbolically. The full
triangular system of upper integrals is advanced backwards by Taylor
series from a finite endpoint. Fourier and endpoint errors have analytic
majorants; Taylor/roundoff errors are checked by increasing precision and
Taylor order and reducing the step size in the public API.
"""

from math import comb
from mpmath import mp


class AlmostHolomorphicEngine:
    def __init__(self, dps, cutoff, divisor_sums, endpoint=None, step_divisor=8):
        self.ctx = mp.clone()
        self.ctx.dps = dps
        self.cutoff = cutoff
        self.endpoint = endpoint
        self.step_divisor = step_divisor
        self._divisor_sums = divisor_sums
        self._zeros = {(): {(0, 0): self.ctx.one}}
        self._halves = {}
        self._envelopes = {}
        self._errors = {}
        self._kernel_bounds = {}
        self._integral_bounds = {}

    def zero_mode(self, word):
        """Dictionary (p,j) -> coefficient of t**p log(t)**j."""
        if word in self._zeros:
            return self._zeros[word]
        c = self.ctx
        k, s = word[0]
        kernel = [(s-1, -c.bernoulli(k)/(2*k))]
        if k == 2:
            kernel.append((-1, 1/(8*c.pi)))
        result = {}
        for (p, j), v in self.zero_mode(word[1:]).items():
            for shift, factor in kernel:
                power = p+shift+1
                if power == 0:
                    key = (0, j+1)
                    result[key] = result.get(key, c.zero)-factor*v/(j+1)
                else:
                    coefficient = -factor*v/power
                    for h in range(j+1):
                        key = (power, j-h)
                        result[key] = result.get(key, c.zero)+coefficient
                        coefficient *= -c.mpf(j-h)/power
        result = {key: v for key, v in result.items() if v}
        self._zeros[word] = result
        return result

    def zero_value(self, word, t):
        c = self.ctx
        logt = c.log(t)
        return c.fsum(v*t**p*logt**j for (p, j), v in self.zero_mode(word).items())

    def _integral_bound(self, degree):
        if degree not in self._integral_bounds:
            c = self.ctx
            term = 1/(2*c.pi)
            terms = [term]
            for j in range(1, degree+1):
                term *= (degree-j+1)/(2*c.pi)
                terms.append(term)
            self._integral_bounds[degree] = c.fsum(terms)
        return self._integral_bounds[degree]

    def _kernel_bound(self, k, a):
        key = (k, a)
        if key not in self._kernel_bounds:
            c = self.ctx
            q = c.exp(-2*c.pi*a)
            # sigma_{k-1}(m) <= m**k holds also at k=2.
            Q = c.polylog(-k, q)/q
            A = abs(c.bernoulli(k)/(2*k))
            if k == 2:
                A += 1/(8*c.pi*a)
            self._kernel_bounds[key] = A+Q*q, Q, q
        return self._kernel_bounds[key]

    def _envelope(self, word, a):
        """Return Z,C,S: |Z_w(u)|<=Z(1+u)^S,
        |H_w(u)-Z_w(u)|<=C exp(-2*pi*u)(1+u)^S for u>=a.
        The log bound uses |log(u)|<=max(1,|log(a)|)*(1+u).
        """
        key = (word, a)
        if key in self._envelopes:
            return self._envelopes[key]
        c = self.ctx
        if not word:
            result = c.one, c.zero, 0
        else:
            k, s = word[0]
            Ztail, Ctail, Stail = self._envelope(word[1:], a)
            F, Q, _ = self._kernel_bound(k, a)
            S = Stail+s
            Z = c.fsum(abs(v) for v in self.zero_mode(word).values())
            Z *= max(c.one, abs(c.log(a)))**len(word)
            C = self._integral_bound(S-1)*(F*Ctail+Q*Ztail)
            result = Z, C, S
        self._envelopes[key] = result
        return result

    def _fourier_error(self, word, a, cutoff):
        key = (word, a, cutoff)
        if key in self._errors:
            return self._errors[key]
        c = self.ctx
        if not word:
            return c.zero
        k, s = word[0]
        Ztail, Ctail, Stail = self._envelope(word[1:], a)
        F, _, q = self._kernel_bound(k, a)
        rho = q*(c.mpf(cutoff+2)/(cutoff+1))**k
        if rho >= 1:
            return c.inf
        Qtail = (cutoff+1)**k*q**cutoff/(1-rho)
        error = self._integral_bound(Stail+s-1)*(
            F*self._fourier_error(word[1:], a, cutoff)+Qtail*(Ztail+Ctail*q))
        self._errors[key] = error
        return error

    def half_bounds(self, word, t, cutoff):
        c = self.ctx
        if not word:
            return c.one, c.zero
        a = min(c.one, t)
        Z, C, S = self._envelope(word, a)
        total = (Z+C*c.exp(-2*c.pi*a))*(1+t)**S
        error = self._fourier_error(word, a, cutoff)*c.exp(-2*c.pi*t)*(1+t)**S
        if self.endpoint is not None:
            R = c.mpf(self.endpoint)
            # Propagate all omitted boundary suffixes through the triangular
            # ODE. The j-fold finite integral is bounded by the product of
            # j one-fold absolute integrals; no factorial saving is assumed.
            prefix = c.one
            boundary = c.zero
            for j, (k, _) in enumerate(word):
                boundary += prefix*self._envelope(word[j:], a)[1]
                prefix *= self._kernel_bound(k, a)[0]
            error += boundary*c.exp(-2*c.pi*R)*(1+R)**S
        return total, error

    def _kernel_jets(self, word, x, order):
        """Taylor coefficients of x*f(x*(1+z)), including the dt factor."""
        c = self.ctx
        rate = 2*c.pi*x
        q = c.exp(-rate)
        q_powers = [q**m for m in range(1, self.cutoff+1)]
        rates = [-rate*m for m in range(1, self.cutoff+1)]
        moments = {}
        for k in dict.fromkeys(k for k, _ in word):
            a = self._divisor_sums(k, self.cutoff)
            terms = [a[m]*q_powers[m-1] for m in range(1, self.cutoff+1)]
            coefficients = []
            for j in range(order):
                coefficients.append(c.fsum(terms))
                terms = [v*r/(j+1) for v, r in zip(terms, rates)]
            moments[k] = coefficients
        kernels = []
        for k, s in word:
            polynomial = [c.mpf(comb(s-1, h)) for h in range(s)]
            coefficients = moments[k]
            scale = x**s
            constant = -c.bernoulli(k)/(2*k)
            jet = []
            for j in range(order):
                count = min(s, j+1)
                value = c.fdot(polynomial[:count], coefficients[j-count+1:j+1][::-1])
                if j < s:
                    value += constant*polynomial[j]
                value *= scale
                if k == 2:
                    value += (-1)**j/(8*c.pi)
                jet.append(value)
            kernels.append(jet)
        return kernels

    def prepare(self, word, t):
        c = self.ctx
        if not word or (word, t) in self._halves:
            return
        if self.endpoint is None:
            raise ValueError("the almost holomorphic backend requires a finite endpoint")
        x = c.mpf(self.endpoint)
        if x < t:
            raise ValueError("integration endpoint must be at least the split point")
        values = [self.zero_value(word[j:], x) for j in range(len(word))]+[c.one]
        order = 2*(c.dps+10)
        divisor = c.mpf(self.step_divisor)
        while x > t:
            target = max(t, x*(1-1/divisor))
            z = (target-x)/x
            kernels = self._kernel_jets(word, x, order)
            child = [c.one]+[c.zero]*order
            updated = [c.zero]*len(word)+[c.one]
            for j in range(len(word)-1, -1, -1):
                kernel = kernels[j]
                if j == len(word)-1:
                    coefficients = [values[j]]+[-kernel[m-1]/m for m in range(1, order+1)]
                else:
                    coefficients = [values[j]]
                    for m in range(1, order+1):
                        coefficients.append(-c.fdot(kernel[:m], child[m-1::-1])/m)
                updated[j] = c.polyval(coefficients[::-1], z)
                child = coefficients
            values, x = updated, target
        for j, value in enumerate(values):
            self._halves[(word[j:], t)] = value

    def half(self, word, t):
        if not word:
            return self.ctx.one
        self.prepare(word, t)
        return self._halves[(word, t)]
