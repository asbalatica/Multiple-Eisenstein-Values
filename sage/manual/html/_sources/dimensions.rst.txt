Dimensions and Hilbert series
=============================

.. module:: mev.dimensions
   :synopsis: Graded ranks, cusp contributions and Hilbert polynomials.

.. currentmodule:: mev

Supply the total modular weight. For example, the first modular period
from the weight-twelve cusp form :math:`\Delta` has assigned weight
fourteen. The quotient :math:`Q_{14,2}` has four top classes and two
additional classes in coradical degree one.

.. sage::

   from mev import Q, Qind, Z, calM
   Q(14, 2).graded_dimensions()
   Qind(14, 2).graded_dimensions()
   calM(14, 2).dimension(), Z(14, 2).dimension()

.. _rank-assumptions:

Interpreting the ranks
----------------------

The package does rational linear algebra over ``QQ``. Its interpretation
of the resulting ranks as dimensions of spaces of real periods follows
the level-one part of the companion manuscript *Dimensions of multiple
Eisenstein values in arbitrary length* (``mev-bounds.tex``, especially
Sections 12–13 and 16–19). The manuscript obtains upper bounds from
relations. Its matching lower bounds use the period orbit bound and the
comparison of monodromy and Mumford–Tate groups stated there. The
dimension formulas and the interpretation of selected representatives
as independent periods carry those assumptions.

A table lookup, an exact pivot calculation, and numerical agreement
answer different questions. In particular, ``t.verify()`` checks an
identity in the chosen comparison. It cannot certify independence of
the underlying real numbers.

Dimensions and cutoffs
----------------------

.. function:: dimension(name, w, r, **kw)

   Return ``Space(name, w, r, **kw).dimension()``. The :doc:`space name
   <spaces>` determines whether the input means exact bidegree, a
   filtered rectangle, or its quotient.

   .. sage::

      from mev import dimension
      [dimension(name, 10, 2) for name in ("M", "calM", "Q", "Qind")]
      [dimension("Q", w, 3) for w in (12, 14, 16, 18)]

   For :math:`w=2n\geq8` and length two, let :math:`a_w` denote
   the result of :func:`cusp_count` evaluated at ``w``. Then

   .. math::

      \begin{aligned}
      \dim M_{2n,2} &= 2n-4+\lfloor(n-3)/2\rfloor+2a_{2n},\\
      \dim\mathcal M_{2n,2} &= n+\binom{n-2}{2}
                                      +2\sum_{j=1}^n a_{2j},\\
      \dim Q_{2n,2} &= n-3+2a_{2n},\\
      \dim Q^{\mathrm{ind}}_{2n,2} &= \lfloor(n-3)/2\rfloor+2a_{2n}.
      \end{aligned}

The dimensions available by formula need not come with the comparison
rows required to reduce an arbitrary input. In this version the following
cases are useful when planning a calculation.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Family
     - Computation without a supplied comparison
   * - ``M``
     - Formulas through length two and elimination of the actual
       words through weight 18. At weight 20 use ``bounds()`` for
       lengths three and four. Length five has rank 32.
   * - ``S`` and ``P``
     - Count products with the two assigned cutoffs.
   * - ``calM``, ``Z`` and ``D``
     - Formulas through length three. Higher lengths include the
       feasible cases through weight 20 and :doc:`the calculations
       for Z in weights 22 and 24 <corners>`.
   * - ``Q``, ``QS``, ``QZ``, ``QP``, ``QD``
     - Take the two increments of the corresponding filtered family.
   * - ``Qind``
     - Count Lyndon terms and the extra lower-degree contributions in
       the supported range.

For a larger cutoff, try ``bounds()``. The top degree of the full
family is often accessible independently. For :math:`r\geq1` and
:math:`n\geq2r` its dimensions are :math:`\binom{n-r}{r}` in
:math:`\mathcal M_{2n,r}` and :math:`\binom{n-r-1}{r-1}` in
:math:`Q_{2n,r}`.

.. sage::

   from mev import calM, Q
   V = calM(24, 4)
   V.top_dimension(), Q(24, 4).top_dimension()
   V.bounds()

Lower bounds from cuspidal walks
--------------------------------

.. module:: mev.subspaces
   :synopsis: Lower bounds and subspaces from known families of periods.

.. currentmodule:: mev

.. function:: walk_profile(w, r)

   Return a dictionary indexed by triples ``(v, j, h)`` of modular
   weight, length and coradical degree. Its entries count the terms
   of the lower bound through weight ``w`` and length ``r``. The constant
   contributes one at ``(0, 0, 0)``. Missing keys contribute zero.
   The result is cached. Make a copy before changing it.

   The initial terms count the all-one words. The two recursions of
   Section 14 of ``mev-bounds.tex`` supply additional generators in
   degree :math:`j-1` for length :math:`j`. Products contribute by
   adding the three indices. The same :ref:`comparison assumptions
   <rank-assumptions>` apply to this lower bound.

   .. sage::

      from mev import walk_profile
      p = walk_profile(14, 2)
      p[14, 2, 1], p[14, 2, 2]

.. function:: walk_bound(w, r, c=None)

   Sum the profile over the whole rectangle, keeping degrees
   :math:`h\leq c`. The default ``c=r`` includes every degree.
   :meth:`Space.bounds` takes this count into account for :func:`calM`
   when the full dimension is unavailable. For actual representatives
   use :meth:`Space.known_subspace`.

   .. sage::

      from mev import walk_bound, walk_profile
      [walk_bound(24, 4, c=j) for j in range(5)]
      walk_bound(24, 4) == sum(walk_profile(24, 4).values())

Hilbert polynomials
-------------------

.. function:: hilbert_polynomial(kind, w, max_length=None, *, coradical=True, comparison=None, cumulative=False)
              hilbert_poly(kind, w, max_length=None, **kw)

   For a filtered family :math:`X`, return

   .. math::

      H^X_w(y,t)=\sum_{r=0}^{R}\sum_{j=0}^r
         \dim_{\mathbb Q}\mathrm{gr}^C_j Q^X_{w,r}\,y^r t^j.

   Here :math:`R` defaults to :math:`\lfloor w/4\rfloor`. Supply
   ``max_length`` to truncate the sum earlier. With ``coradical=False``
   specialize :math:`t=1`. The name ``'M'`` uses exact bidegrees directly,
   while ``'Qind'`` uses the indecomposables.
   For the filtered families, ``cumulative=True`` instead takes
   length increments **within** the weight cutoff. See
   :doc:`hilbert` for the specializations.

   .. sage::

      from mev import hilbert_polynomial, Q
      H = hilbert_polynomial("calM", 14)
      H
      H[2, 1], H[2, 2]
      H[2, 1] + H[2, 2] == Q(14, 2).dimension()
      hilbert_polynomial("calM", 14, coradical=False)

.. function:: hilbert_polynomials(kind, w, max_length=None, *, include_odd=False, **kw)

   Return a dictionary indexed by even weights up to ``w``. Set
   ``include_odd=True`` to include the odd indices. Remaining options
   are passed to :func:`hilbert_polynomial`.

.. function:: coradical_polynomial(space)

   Return the polynomial in :math:`t` for the coradical grades of a
   single :class:`Space`. Its value at one is the dimension.

.. function:: hilbert_series(kind, w, max_length=None, *, comparison=None, coradical=True, half_weight=True, cumulative=False)

   Return the finite polynomial
   :math:`\sum_{0\le n\le\lfloor w/2\rfloor}z^n H^{\mathrm{kind}}_{2n}(y,t)`
   over the integers. Thus the exponent of :math:`z` records **half**
   the modular weight. The input ``w`` still uses the full weight.
   Set ``half_weight=False`` for :math:`x^{2n}`. The options
   ``coradical`` and ``cumulative`` apply to each coefficient.

   .. sage::

      from mev import hilbert_series
      hilbert_series("S", 8)

Cusp forms and generators
-------------------------

.. function:: cusp_count(w)
              cumulative_cusps(w)

   Count triples ``(d, j, a)`` for :func:`L` of cost :math:`d+2j+2`
   equal to ``w``, or at most ``w``, respectively. For even :math:`w\ge14`
   the first count is :math:`\lfloor((w/2-4)^2+6)/12\rfloor`.
   It vanishes at odd weights and below fourteen.

   .. sage::

      from mev import cusp_count, cumulative_cusps
      [(w, cusp_count(w), cumulative_cusps(w)) for w in (12, 14, 16, 18)]

.. function:: algebra_generators(w, r)

   Return the number of generators in each coradical degree of the
   algebra generated through both cutoffs. Use :class:`A` for this algebra
   and its finite pieces. For actual lifts of fixed weight use
   :meth:`MultiEisensteins.algebra_generators`.

   .. sage::

      from mev import algebra_generators
      algebra_generators(14, 2)

.. function:: triple_ranks(w)

   Return the rational ranks used at length three through weight ``w``.
   ``K`` counts the cuspidal rows, ``K_plus`` their plus part and
   ``K_raw`` the joint rows after restoring the all-one coordinates.
   The defect ``delta = K_raw - K`` is the rank of the
   :func:`triple_constraints` matrix. The keys ``mixed`` and
   ``parabolic`` record the other contributions in coradical degree two.

   .. sage::

      from mev import triple_ranks, triple_constraints
      d = triple_ranks(18)
      d
      keys, A = triple_constraints(18)
      A.rank() == d["delta"]
