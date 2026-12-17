Computing Hilbert polynomials
==============================

.. module:: mev.hilbert
   :synopsis: Rational fixed-length series and weight quasi-polynomials.

.. currentmodule:: mev

The polynomial at one weight
------------------------------

For a filtered family :math:`X` and cutoffs :math:`(w,r)`, the default
polynomial records the **new classes** at weight :math:`w` in lengths
up to :math:`r`. The exponent of :math:`y` marks length and that of
:math:`t` marks coradical degree. For example, the coefficient of
:math:`y^4t^3` below is the dimension of
:math:`\mathrm{gr}^C_3 Q^Z_{22,4}`. See :doc:`corners` for this calculation.

.. sage::

   from mev import Z, QZ, hilbert_poly
   V = Z(22, 5)
   H = V.hilbert_polynomial()
   H
   H == hilbert_poly("Z", 22)
   H[4, 3], H[4, 4], QZ(22, 4).dimension()
   V.length_polynomial()
   V.hilbert_polynomials()[18]

Three different specializations are useful. Setting :math:`t=1`
gives a polynomial in length. Setting ``cumulative=True`` takes
successive length increments of :math:`X_{w,r}` at fixed weight
cutoff. Finally the coradical polynomial counts each graded piece
of the specified space, including all lower weights for a rectangle.

.. sage::

   from mev import Z
   V = Z(22, 5)
   V.filtration("length")
   V.length_polynomial(cumulative=True)
   V.filtration("coradical")
   V.coradical_polynomial()
   V.hilbert_polynomial(cumulative=True)(1, 1) == V.dimension()
   V.coradical_polynomial()(1) == V.dimension()

The coefficient of :math:`y^lt^j` in the cumulative polynomial is

.. math::

   \dim \mathrm{gr}^C_j X_{w,l}-\dim \mathrm{gr}^C_j X_{w,l-1}.

Here :math:`X_{w,-1}=0`. For :func:`M` the spaces at exact weight
and length need not form an increasing sequence. Their polynomial
counts the separate spans. The cumulative option requires a filtered
family. A comparison without specified test orders still permits
``coradical=False``.

Top degrees and bounds
-----------------------

.. function:: top_polynomial(kind, w, max_length=None, *, comparison=None, cumulative=False)

   Return the diagonal of the bivariate polynomial as a polynomial
   in :math:`y`. The coefficient of :math:`y^\ell` counts
   :math:`\mathrm{gr}^C_\ell` at length :math:`\ell`. This calculation
   can use a top symbol even when a lower grade remains undetermined.
   For :func:`M` it includes every component of the symbol on the
   actual exact-weight words, including components of lower assigned
   weight. For :func:`Q` the latter components vanish in the quotient.

   .. sage::

      from mev import M, Q, top_polynomial
      M(22, 5).top_polynomial()
      top_polynomial("Q", 22)
      M(22, 3).gr(3).dimension()

.. function:: hilbert_polynomial_bounds(kind, w, max_length=None, *, comparison=None, cumulative=False)

   Return lower and upper polynomials at :math:`t=1`. The inequalities
   hold coefficient by coefficient. With ``cumulative=True`` a lower
   bound for a length increment subtracts the preceding upper bound.
   The upper bound uses the opposite subtraction. Equal endpoints
   determine the length polynomial even when its graded pieces are
   unavailable.

   .. sage::

      from mev import M, Z, hilbert_polynomial_bounds
      lo, hi = hilbert_polynomial_bounds("M", 20)
      lo, hi
      hi - lo
      V = Z(24, 6)
      lo, hi = V.hilbert_polynomial_bounds()
      lo == hi == V.length_polynomial()

Finite series
-------------

:func:`hilbert_series` assembles these polynomials in an additional
variable :math:`z=x^2`. Use ``half_weight=False`` to put the full
modular weight in the exponent of :math:`x`. The result belongs to
a Sage polynomial ring over the integers. No extrapolation fills in
a missing rank.

.. sage::

   from mev import S, Z, hilbert_series
   hilbert_series("S", 10)
   F = Z(18, 4).hilbert_series(half_weight=False)
   F[18, 3, 3]
   F(1, 1, 1) == Z(18, 4).dim()
   S(18, 4).hilbert_poly(cumulative=True) == S(18, 4).hilbert_series()(1, *S(18, 4).hilbert_poly().parent().gens())

Rational functions at a fixed length
-------------------------------------

.. function:: weight_series(kind, r, j=None, *, cumulative=False)

   Return a rational function in :math:`z`. Its coefficient at
   :math:`z^n` is the dimension at weight :math:`2n` and length
   :math:`r`. Set ``j`` to retain just one coradical degree.
   The default counts the two successive increments for a filtered
   family. Set ``cumulative=True`` for the whole filtered rectangle.

   This works for :func:`S` and :func:`P` in every length, and for
   the other families through length two. Further cases include the
   highest degree for :func:`calM`, :func:`D` and :func:`Qind`
   and degree two for :func:`Z` in length three. A missing rational
   formula raises :exc:`ComparisonRequired`. Finite polynomials may
   still be available.

   .. sage::

      from mev import weight_series
      weight_series("S", 2, 2)
      weight_series("Z", 2, 2)
      weight_series("Z", 3, 2)
      weight_series("calM", 4, 4)

   For example, put :math:`b=2j-r` and :math:`c=r-j`. In :func:`S`,
   :math:`b` counts single zeta factors and :math:`c` counts modular
   factors. Negative counts give zero. In the other cases the formula
   is

   .. math::

      \frac{z^{2b}D_c(z)}{\prod_{i=1}^b(1-z^i)},\qquad
      D_0=1,\qquad D_c=\frac1c\sum_{i=1}^c B(z^i)D_{c-i}(z),
      \qquad B(z)=\frac{z^7}{(1-z)(1-z^2)(1-z^3)}.

   The recurrence includes repeated modular factors.
   For :func:`P` replace :math:`B` by :math:`2B` and the single zeta
   factor by :math:`(z^2/(1-z))^b`. The latter counts ordered words.

.. function:: hilbert_quasipolynomial(kind, r, j=None, *, cumulative=False)

   Convert :func:`weight_series` to an exact coefficient formula.
   This uses partial fractions over the rationals. It does not
   interpolate sampled dimensions.

   .. sage::

      from mev import S, hilbert_quasipolynomial
      h = hilbert_quasipolynomial("S", 4, cumulative=True)
      h
      h.period, h.degree, h.threshold
      h[11]
      h(11), h.at_weight(22), S(22, 4).dim()
      h(100) == h.piece(100)(100)

.. class:: HilbertQuasipolynomial(series)

   Construct a formula for a rational series with cyclotomic poles.
   ``series`` retains the generating function. ``period`` is the least
   common multiple of the orders of its poles, ``degree`` is the
   maximal eventual degree and ``threshold`` bounds the finite
   corrections.

   .. method:: __call__(n)
               at_weight(w)

      Evaluate the coefficient of :math:`z^n` including initial
      corrections. The second form takes the full modular weight and
      returns zero at odd weights.

   .. method:: piece(i)
               pieces()

      ``piece(i)`` or ``h[i]`` gives the eventual Sage polynomial
      in :math:`n` for one residue class modulo ``period``.
      ``pieces()`` lists all residue classes in order, starting at zero.
      The polynomial part of the rational function supplies the
      initial corrections. For example, the unit occurs only in weight zero.

      .. sage::

         from mev import hilbert_quasipolynomial
         h = hilbert_quasipolynomial("S", 0)
         h.pieces(), h.polynomial_part, h.threshold
         h(0), h(1)

Upper and lower coefficients
-----------------------------

.. function:: hilbert_bound_series(r)
              hilbert_quasipolynomial_bounds(r)

   Return the two series or their coefficient formulas for the
   cumulative dimension of :func:`calM`. The lower series counts
   :func:`P`. The upper series uses the level-one analytic bound of
   Section 12. Their coefficients need not be sharp.

   .. sage::

      from mev import hilbert_quasipolynomial_bounds, calM
      lo, hi = hilbert_quasipolynomial_bounds(3)
      lo(9), calM(18, 3).dimension(), hi(9)

.. function:: analytic_upper(w, r)

   Take the upper coefficient, using the available joint comparison
   bounds for particular weights as well. Use :meth:`Space.bounds` to
   include further information on the chosen space. The interpretation
   of lower bounds follows :ref:`rank-assumptions`.
