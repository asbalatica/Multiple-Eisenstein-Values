MultiEisenstein for SageMath
============================

This package computes critical multiple Eisenstein values at level one.
It uses the real regularized Mellin convention of *Dimensions of multiple
Eisenstein values in arbitrary length*. Weights are even and at least
four. A letter ``(k, s)`` has ``1 <= s < k``.

Getting started
---------------

Start Sage in the directory containing ``examples.sage``. The compressed
tables in ``mev/data`` are part of the package. The examples and the
unit tests run without a network connection. In a Sage session run

.. code-block:: python

    from mev import MultiEisenstein, MultiEisensteins, M, calM, Q, S, Z
    x = MultiEisenstein((4, 1), (6, 1))
    x.n(digits=30, algorithm="check")
    V = Z(10, 2)
    V.dimension(), V.basis(), V.filtration()
    d = V.reduction(x)
    print(d.explain())
    assert d.verify()
    load("examples.sage")

For installation in an existing SageMath environment, run the following
in that environment's shell from the directory with ``pyproject.toml``.
A local wheel can also be installed with ``python -m pip install --no-deps``
followed by its path. SageMath, mpmath and SymPy must be available.
The package has been tested with SageMath 10.9 and Python 3.12.

.. code-block:: sh

    python -m pip install --no-build-isolation --no-deps .
    python -m unittest discover -s tests -v

The alternate import ``from multiple_eisenstein import MultiEisenstein``
uses the same parent. Read the
`reference manual (PDF) <manual/MultiEisenstein-reference.pdf>`_ or open
``manual/html/index.html`` in a browser for the offline HTML edition.
In the development tree, the HTML manual is at ``docs/html/index.html``.

Spaces and Hilbert polynomials
-------------------------------

``M(w, r)`` uses exact weight and length. ``calM(w, r)`` uses both
cutoffs. ``S`` allows products of single zeta values and modular
L-values. ``Z`` allows all multizetas and products of modular L-values
in the MEV rectangle. ``P`` and ``D`` are the product space and its
saturation described in the paper. ``Q``, ``QS``, ``QZ``, ``QP`` and ``QD``
give the associated quotients. ``Qind`` removes products from ``Q``.

.. code-block:: python

    from mev import Z, S, hilbert_polynomial, hilbert_quasipolynomial
    V = Z(22, 5)
    assert V.dim() == 159
    assert V.filtration("length") == (1, 11, 58, 119, 153, 159)
    assert V.filtration("coradical") == (1, 22, 65, 120, 153, 159)
    H = V.hilbert_polynomial()
    assert H == hilbert_polynomial("Z", 22)
    assert H[4, 3] == 1 and H[4, 4] == 18
    assert V.length_polynomial(cumulative=True)(1) == V.dim()
    assert V.coradical_polynomial()(1) == V.dim()
    assert V.hilbert_series()(1, 1, 1) == V.dim()
    h = hilbert_quasipolynomial("S", 4, cumulative=True)
    assert h(11) == h.at_weight(22) == S(22, 4).dim()

In the default polynomial ``y`` marks length and ``t`` marks coradical
degree in the associated quotient at one weight. With ``cumulative=True``
the polynomial counts length increments within the weight cutoff.
The finite series also uses ``z`` for half the weight. Rational
fixed-length series and their residue polynomials are available in all
lengths for ``S`` and ``P``, through length two for the other spaces, and
for further individual grades. Use ``h.piece(i)`` for the polynomial
on one residue class and ``h(n)`` to include initial exceptions.

Sage multizetas and modular periods
-----------------------------------

``MultiZeta`` is Sage's native ``Multizeta``. A numerator of zeta weight
``N`` maps to the normalized period divided by ``(2*pi)**N``, term by
term. For a polynomial output, ``T`` denotes ``1/(2*pi)`` and
``Ld_j_a`` denotes the normalized completed modular L-value
``L(d, j, a)``. Repeated modular factors produce powers. The cusp basis
is the triangular rational basis starting with the terms ``q**a``.

.. code-block:: python

    from sage.all import QQ
    from sage.modular.multiple_zeta import Multizeta, Multizetas
    from mev import MultiEisenstein, L, xi, from_multizeta
    y = MultiEisenstein(4, 10, 2, 5)
    assert y.reduce_Z() == L(12)/540 - xi(3)/71280
    p = y.reduce_Z(output="sage", basis="brown")
    assert p.parent().base_ring() is Multizetas(QQ)
    assert p[3, 0] == -Multizeta(3)/71280
    assert from_multizeta(p) == y
    assert Multizeta(3) * L(12) == xi(3) * L(12)
    c = y.multizeta_coefficients(basis="filtration")

``basis="brown"`` and ``basis="filtration"`` use Sage's native algorithms
for whole numerators through ``SAGE_MAX_WEIGHT``. Above that bound
``to_multizeta()`` returns ``MultizetaFactors``. Each factor is a native
Sage multizeta and ``from_multizeta`` accepts both output formats.
Default MEV reduction can also use the supplied low-depth formulas. See the
`Sage multizeta reference <https://doc.sagemath.org/html/en/reference/modfrm/sage/modular/multiple_zeta.html>`_.

Scope and verification
----------------------

* Ranks of the stated rational comparison matrices are exact. Their
  interpretation as period dimensions uses the orbit and comparison
  hypotheses in the paper. The associator identities used here are
  proved formulas. The package keeps the two cutoffs separate.
* The built-in tables handle all critical words through weight 18.
  Higher tables and formulas extend particular calculations. There
  are double reductions through weight 44 and a further computation
  when a double table is absent. The general weight-20 presentation
  can retain unresolved columns.
* Dimension formulas for the filtered spaces extend through length
  three. The product formulas for ``S`` and ``P`` work in every length.
  At higher lengths the full filtered dimensions include weights
  through 20 and the explicit ``Z`` computations through 24. See the
  manual for the derivation, further grades and quotient bases.
* Use ``bounds()`` and ``known_subspace()`` for partial information.
  ``top_polynomial()`` and ``hilbert_polynomial_bounds()`` give
  top-degree ranks and coefficientwise bounds in length.
  ``ComparisonRequired`` signals missing comparison data.
  ``NotInSpace`` signals a nonzero remainder in a known comparison.
  A supplied ``Comparison`` can use exact operators, tests or
  relations. A reduction's ``verify()`` checks all terms in the chosen
  comparison. Numerical recognition by ``guess_reduction`` is separate.
* Direct numerical evaluation uses ``algorithm="fourier"``,
  ``"boisan"`` or ``"brown"``. See the manual and
  `Boisan's thesis <https://hal.science/tel-05677029v1>`_ for the methods.
  Increasing precision and comparing evaluations provide numerical
  checks. The output is not an interval certificate.

The ``tools`` directory contains optional table generators and checks.
Run ``python tools/check_presentation.py`` in the Sage environment for
the general tables and ``python tools/verify_z24.py`` for the
weight-24 explicit subspace. The first comparison generator uses the companion
``mev-bounds/verify`` scripts. The higher comparison generators can use
the lists of binary probes in ``mev-bounds/results``. These inputs are
only needed to regenerate data. ``tools/check_sibling.py`` accepts the
path to the original MEV project with its numerical data.
