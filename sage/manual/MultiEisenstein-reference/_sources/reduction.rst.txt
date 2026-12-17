Exact reduction and comparison limits
======================================

.. module:: mev.reduction
   :synopsis: Single and double identities, comparison tables and explicit reduction.

.. currentmodule:: mev

The same value can have several useful expressions. To choose one, decide
which generators you want in the answer. For example, the double
:math:`\Lambda(4,6;1,2)` has an expression in single Eisenstein values,
an expression in normalized zeta values, and zero image in :math:`Q_{10,2}`.

.. sage::

   from mev import MEV, reduce_double, Q
   u = ((4, 1), (6, 2))
   x = MEV(u)
   reduce_double(u)
   x.as_multizeta()
   Q(10, 2).reduce(x)
   x.is_zero()

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Call
     - Requested result
   * - ``x.simplify_dual()``
     - Preferred reflected word, with the sign included.
   * - ``x.simplify()``
     - Known identities, retaining complementary Eisenstein terms.
   * - ``x.simplify_full(V)``
     - Representatives in a specified space or list.
   * - ``V.reduction(x)``
     - Coordinates, pivot steps and lower terms.
   * - ``x.as_multizeta()``
     - Only normalized multizetas and modular periods.
   * - ``x.phi()``
     - Normalized odd words with modular coefficients.

Single values
-------------

For a single letter the even-exponent formula is

.. math::

   \Lambda(k;s)=\frac{(-1)^{s/2}B_sB_{k-s}}{2s(k-s)}
   \qquad (s\ \text{even}).

For odd exponents the endpoints satisfy

.. math::

   \Lambda(k;1)=(-1)^{k/2-1}\frac{(k-2)!}{2}\,\xi(k-1),
   \qquad
   \Lambda(k;k-1)=(-1)^{k/2}\Lambda(k;1).

All interior odd exponents give zero. For a repeated letter, the shuffle
identity gives the divided power :math:`\Lambda((k,s)^r)=\Lambda(k;s)^r/r!`.

.. sage::

   from mev import MEV
   [MEV(4, s).simplify() for s in (1, 2, 3)]
   [MEV(6, s).simplify() for s in (1, 3, 5)]
   MEV(4, 4, 2, 2).simplify()

Double and explicit reductions
------------------------------

.. function:: reduce_double(u)

   Reduce a critical word of length at most two to the selected
   Eisenstein representatives. Supply one index sequence, in pairs
   or in flat order. Longer words raise ``ValueError``. The double
   reduction uses the tables through weight 44 in ``mev/data``.
   A missing higher-weight table
   triggers a rational computation.

   .. sage::

      from mev import MEV, reduce_double
      y = reduce_double((4, 6, 1, 2))
      y
      y.is_equal(MEV(4, 6, 1, 2))

.. function:: reduce_Z(x, w=None, r=None, *, trace=False, comparison=None, output="mev", basis=None)

   With neither cutoff, request ``x.as_multizeta()``. With both cutoffs,
   use the ordered basis of :func:`Z` at ``(w, r)``. In the latter case
   ``trace=True`` returns a :class:`Reduction` and ``comparison`` can
   specify a :class:`Comparison`. Supplying only one cutoff, or asking
   for a trace without cutoffs, raises ``ValueError``.

   Use ``output="sage"`` for a polynomial over ``Multizetas(QQ)``, or
   ``output="coefficients"`` for a dictionary. With either choice
   ``basis="brown"`` calls Sage's Hoffman reduction and
   ``basis="filtration"`` selects its filtration basis. Request a trace
   separately and convert its ``result`` with ``to_multizeta()``.
   See :doc:`native` for the normalization and inverse map.

   .. sage::

      from mev import MEV, reduce_Z
      x = MEV(6, 8, 1, 2)
      reduce_Z(x)
      t = reduce_Z(x, 14, 2, trace=True)
      t.verify(), len(t.coordinates)

   Weight fourteen illustrates why the target space matters. The two
   exponents below differ by one. The second word has a complementary
   cusp component outside :math:`Z_{14,2}`.

   .. sage::

      from mev import MEV, Z
      V = Z(14, 2)
      [MEV(6, 8, 1, s) in V for s in (2, 3)]

.. function:: correct_word(u)

   Subtract the combination of all-one words with the same full-length
   symbol. The output is an Eisenstein expression whose top symbol
   vanishes. Lower coradical terms can survive. Use a tuple of pairs,
   as returned by :func:`words` or :func:`mev.algebra.word`.

   At the Sage prompt, pass literal indices through ``word`` first.
   Some raw tuples of Sage integers cause a ``TypeError`` in the
   rational symbol calculation. The conversion gives Python integers.

   .. sage::

      from mev import MEV, correct_word
      from mev.algebra import word
      u = word((6, 1), (8, 7))
      y = correct_word(u)
      y
      MEV(u).filtration(), y.filtration(), y.symbol()

When a comparison is missing
-----------------------------

.. data:: TABLE_LIMIT
          DOUBLE_COMPARISON_LIMIT
          DOUBLE_TABLE_LIMIT

   Modular weight cutoff for the general comparison tables. Separate
   data extend the double comparison. The cutoff for
   :func:`reduce_double` and Sage's :data:`SAGE_MAX_WEIGHT` refer to
   different calculations.

   .. sage::

      from mev import TABLE_LIMIT, DOUBLE_COMPARISON_LIMIT, DOUBLE_TABLE_LIMIT
      TABLE_LIMIT, DOUBLE_COMPARISON_LIMIT, DOUBLE_TABLE_LIMIT

   At weight 20 the package also uses endpoint identities. Some
   higher-length expressions can still require additional comparison
   columns. Above the general cutoff there are direct identities for
   singles, repeated letters, and some reflected words. A dimension or
   a top symbol may be available even when reduction of a particular
   word requires further information.

.. exception:: NotInSpace

   A ``ValueError`` raised when a nonzero remainder survives in the
   comparison for the requested target. For example,
   ``MEV(6, 8, 1, 3).as_multizeta()`` leaves a complementary cusp term.
   Inspect the full expression with ``simplify()`` or choose a larger
   target.

.. exception:: ComparisonRequired

   A ``NotImplementedError`` raised when the available identities or
   comparison columns do not decide the requested calculation.
   Membership is then undetermined. Use :meth:`Space.bounds` for
   available dimension bounds or supply an exact :class:`Comparison`.

   A call to ``x.n()`` integrates the word directly and often works
   without a symbolic reduction. Its output is numerical evidence.
